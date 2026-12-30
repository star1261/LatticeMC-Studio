"""Experimental implicit external air for Studio v1 ORANGE geometry.

Pure byte transformation. No I/O, monkey patches, or material remapping.
Import from the Studio root with "from rect.lab.candidate import geometry_bytes".
"""
from rect import rect_input


def implicit_air(v1):
    """Replace only the final explicit World shell of Studio v1."""
    if not isinstance(v1, bytes):
        raise TypeError("expected the original v1 geometry bytes")
    world = rect_input._world()
    if (world["volume_labels"] != ["[EXTERIOR]", "Water", "World"] or
            len(world["volumes"]) != 3 or world["parent_volumes"] != [1] or
            world["volumes"][-1].get("flags") != 1 or
            world["volumes"][-1].get("faces") != list(range(12))):
        raise ValueError("unrecognized v1 world")
    old = rect_input._json(world)
    prefix = b'{"_format":"ORANGE","_version":0,"_units":"cgs","universes":['
    if not v1.startswith(prefix + old + b',{"_type":"rectarray",'):
        raise ValueError("expected the explicit Studio v1 world and rectarray")
    # Celeritas requires the background at the end, with an explicit faces
    # field. The unchanged World label still maps to the canonical G4 world.
    world["volumes"][-1] = {"faces": [], "zorder": "B"}
    return b"".join((prefix, rect_input._json(world),
                     memoryview(v1)[len(prefix) + len(old):]))


def geometry_bytes(labels, n):
    """Candidate drop-in for rect_input.geometry_bytes, never enabled by default."""
    return implicit_air(rect_input.geometry_bytes(labels, n))
