"""Build a Celeritas 0.7.1 ORANGE rectilinear phantom in native CGS units.

Input bytes are already resampled and oriented in scanner-independent phantom
coordinates. Storage order is [x][y][z], with increasing z contiguous. No
patient metadata are needed. The geometry itself must remain local.
"""
import argparse
import json
from pathlib import Path


LEAVES = ("AirInsert", "Water", "LungInsert", "SoftInsert", "BoneInsert")
SHAPES = (50, 100)
_DIGITS = bytes.maketrans(bytes(range(5)), b"23456")
_PLANES = ("px", "px", "py", "py", "pz", "pz")


def _box(half):
    return [[-half] * 3, [half] * 3]


def _world():
    # The top-level box clips the phantom. RectArrayInserter replaces its
    # outermost grid planes by infinities to avoid coincident boundaries.
    inside = "0 1 ~ & 2 & 3 ~ & 4 & 5 ~ &"
    return {
        "_type": "unit", "md": {"name": "world"}, "bbox": _box(30),
        "surfaces": {"types": _PLANES * 2, "sizes": [1] * 12,
                     "data": [-30, 30] * 3 + [-15, 15] * 3},
        "volume_labels": ["[EXTERIOR]", "Water", "World"],
        "volumes": [
            {"faces": list(range(6)), "flags": 1, "logic": inside + " ~"},
            {"faces": list(range(6, 12)), "bbox": _box(15), "logic": inside},
            {"faces": list(range(12)), "bbox": _box(30), "flags": 1,
             "logic": inside + " 6 7 ~ & 8 & 9 ~ & 10 & 11 ~ & ~ &"},
        ],
        "parent_volumes": [1], "daughters": [1], "transforms": [[]],
    }


def _leaf(label):
    # These five universes fill their parent cells. All placements use the
    # identity transform and the common phantom frame. Use no internal faces.
    return {
        "_type": "unit", "md": {"name": "fill_" + label}, "bbox": _box(15),
        "surfaces": {"types": [], "sizes": [], "data": []},
        "volume_labels": ["[EXTERIOR]", label],
        "volumes": [
            {"faces": [], "flags": 2, "logic": "* ~", "zorder": "x"},
            {"faces": [], "bbox": _box(15), "logic": "*"},
        ],
    }


def _json(value):
    return json.dumps(value, ensure_ascii=True, allow_nan=False, separators=(",", ":")).encode("ascii")


def _labels(labels, n):
    if type(n) is not int or n not in SHAPES:
        raise ValueError("expected 50 or 100 voxels per axis")
    v = memoryview(labels)
    if not (v.c_contiguous and v.itemsize == 1 and v.format == "B"
            and v.shape in ((n**3,), (n, n, n))):
        raise ValueError("expected a contiguous unsigned byte grid [x,y,z], z fastest")
    values = v.tobytes()
    if max(values) >= len(LEAVES):
        raise ValueError("material IDs must be in 0..4")
    return values


def geometry_bytes(labels, n):
    """Return the complete geometry JSON, accepted by OrangeParams::from_json."""
    values = _labels(labels, n)
    edges = [(2 * j - n) * 15 / n for j in range(n + 1)]
    # Compact arrays avoid allocating millions of Python integer objects.
    daughters = ",".join(values.translate(_DIGITS).decode("ascii")).encode("ascii")
    rect = _json({"_type": "rectarray", "md": {"name": "phantom"},
                  "x": edges, "y": edges, "z": edges})
    rect = b"".join((rect[:-1], b',"daughters":[', daughters,
                     b'],"translations":[', b"0,0,0," * (len(values) - 1), b"0,0,0]}"))
    units = [_json(_world()), rect, *(_json(_leaf(label)) for label in LEAVES)]
    return b"".join((b'{"_format":"ORANGE","_version":0,"_units":"cgs","universes":[',
                     b",".join(units), b"]}\n"))


def write_geometry(path, labels, n):
    """Create one local file or validate an identical existing one. Return its path."""
    path = Path(path)
    if path.suffix != ".json" or path.is_symlink():
        raise ValueError("choose a non-linked output path ending in .json")
    body = geometry_bytes(labels, n)
    try:
        with path.open("xb") as stream:
            stream.write(body)
    except FileExistsError:
        if not path.is_file() or path.stat().st_size != len(body) or path.read_bytes() != body:
            raise FileExistsError("refusing to replace a different geometry")
    return path


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("labels", type=Path, help="unsigned 8-bit volume in XYZ order, z fastest")
    ap.add_argument("geometry", type=Path, help="output ORANGE JSON")
    ap.add_argument("--n", type=int, choices=SHAPES, help="grid width, inferred from size by default")
    args = ap.parse_args()
    sizes = {n ** 3: n for n in SHAPES}
    n = sizes.get(args.labels.stat().st_size)
    if n is None or args.n not in (None, n):
        ap.error("file length does not match the expected cubic volume")
    write_geometry(args.geometry, args.labels.read_bytes(), n)
    print("ORANGE geometry ready", n, "cells per axis,", 300 // n, "mm pitch")


if __name__ == "__main__":
    main()
