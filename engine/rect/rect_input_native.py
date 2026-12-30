"""ORANGE rectilinear geometry for a full native CT grid.

The historical ``rect_input`` module is kept byte-for-byte for the archived
50^3 / 100^3 path and its pinned ``liborange`` receipt.  This module is only
used by the native writer and adds independent per-axis edges, a non-cubic
phantom and a world box that keeps the historical 150 mm margin around the
phantom.  Geometry JSON is in native Celeritas CGS centimetres; the API takes
millimetres, exactly like the shared Python geometry contract.
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path


LEAVES = ("AirInsert", "Water", "LungInsert", "SoftInsert", "BoneInsert")
_DIGITS = bytes.maketrans(bytes(range(5)), b"23456")
_PLANES = ("px", "px", "py", "py", "pz", "pz")


def _json(value):
    return json.dumps(value, ensure_ascii=True, allow_nan=False, separators=(",", ":")).encode("ascii")


def native_half(shape, spacing_mm):
    """Phantom half extent per axis in cm; also the cell edge expression."""
    return [n * s / 20.0 for n, s in zip(shape, spacing_mm)]


def _edges(n, half):
    # StudioCtNav's generic branch computes edge(a,k) with this same expression.
    return [(2 * j - n) * half / n for j in range(n + 1)]


def _dimensions(shape):
    if (not isinstance(shape, (list, tuple)) or len(shape) != 3
            or not all(type(v) is int and 3 <= v <= 1_000_000 for v in shape)):
        raise ValueError("native grid needs three integer dimensions of at least 3")
    total = math.prod(shape)
    if total > 2_000_000_000:
        raise ValueError("native grid has too many voxels")
    return tuple(shape)


def _spacing(spacing_mm):
    if not isinstance(spacing_mm, (list, tuple)) or len(spacing_mm) != 3:
        raise ValueError("native grid needs three axis spacings in millimetres")
    out = []
    for value in spacing_mm:
        if isinstance(value, bool) or not isinstance(value, (int, float)):
            raise ValueError("native grid spacings must be finite positive numbers")
        value = float(value)
        if not math.isfinite(value) or value <= 0.0:
            raise ValueError("native grid spacings must be finite positive numbers")
        out.append(value)
    return tuple(out)


def _labels(labels, shape):
    total = math.prod(shape)
    v = memoryview(labels)
    if not (v.c_contiguous and v.itemsize == 1 and v.format == "B"
            and v.shape in ((total,), tuple(shape))):
        raise ValueError("expected a contiguous unsigned byte grid [x,y,z], z fastest")
    values = v.tobytes()
    if max(values) >= len(LEAVES):
        raise ValueError("material IDs must be in 0..4")
    return values


def _box(half):
    return [[-half[0], -half[1], -half[2]], [half[0], half[1], half[2]]]


def _world(half):
    world = [h + 15.0 for h in half]
    inside = "0 1 ~ & 2 & 3 ~ & 4 & 5 ~ &"
    return {
        "_type": "unit", "md": {"name": "world"}, "bbox": _box(world),
        "surfaces": {"types": _PLANES * 2, "sizes": [1] * 12,
                     "data": [-world[0], world[0], -world[1], world[1],
                              -world[2], world[2],
                              -half[0], half[0], -half[1], half[1],
                              -half[2], half[2]]},
        "volume_labels": ["[EXTERIOR]", "Water", "World"],
        "volumes": [
            {"faces": list(range(6)), "flags": 1, "logic": inside + " ~"},
            {"faces": list(range(6, 12)), "bbox": _box(half), "logic": inside},
            {"faces": list(range(12)), "bbox": _box(world), "flags": 1,
             "logic": inside + " 6 7 ~ & 8 & 9 ~ & 10 & 11 ~ & ~ &"},
        ],
        "parent_volumes": [1], "daughters": [1], "transforms": [[]],
    }


def _leaf(label, half):
    return {
        "_type": "unit", "md": {"name": "fill_" + label}, "bbox": _box(half),
        "surfaces": {"types": [], "sizes": [], "data": []},
        "volume_labels": ["[EXTERIOR]", label],
        "volumes": [
            {"faces": [], "flags": 2, "logic": "* ~", "zorder": "x"},
            {"faces": [], "bbox": _box(half), "logic": "*"},
        ],
    }


def geometry_bytes_native(labels, shape, spacing_mm):
    """Return complete ORANGE JSON for a native CT grid.

    ``labels`` is the material array flattened in [x][y][z] order (z fastest)
    and has the same shape as the dose grid.  Each axis gets independent
    edges; the phantom half extents are (n_a * spacing_a)/2 and the world
    half extents add 150 mm per axis.
    """
    shape = _dimensions(shape)
    spacing = _spacing(spacing_mm)
    values = _labels(labels, shape)
    half = native_half(shape, spacing)
    edges = [_edges(shape[a], half[a]) for a in range(3)]
    daughters = ",".join(values.translate(_DIGITS).decode("ascii")).encode("ascii")
    rect = _json({"_type": "rectarray", "md": {"name": "phantom"},
                  "x": edges[0], "y": edges[1], "z": edges[2]})
    rect = b"".join((rect[:-1], b',"daughters":[', daughters,
                     b'],"translations":[', b"0,0,0," * (len(values) - 1), b"0,0,0]}"))
    units = [_json(_world(half)), rect, *(_json(_leaf(label, half)) for label in LEAVES)]
    return b"".join((b'{"_format":"ORANGE","_version":0,"_units":"cgs","universes":[',
                     b",".join(units), b"]}\n"))


def write_geometry_native(path, labels, shape, spacing_mm):
    """Create one native geometry file or validate an identical existing one."""
    path = Path(path)
    if path.suffix != ".json" or path.is_symlink():
        raise ValueError("choose a non-linked output path ending in .json")
    body = geometry_bytes_native(labels, shape, spacing_mm)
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
    ap.add_argument("--shape", nargs=3, type=int, required=True, metavar=("NX", "NY", "NZ"))
    ap.add_argument("--spacing", nargs=3, type=float, required=True, metavar=("DX", "DY", "DZ"),
                    help="axis spacing in millimetres")
    args = ap.parse_args()
    shape = tuple(args.shape)
    if args.labels.stat().st_size != math.prod(shape):
        ap.error("file length does not match the native grid shape")
    write_geometry_native(args.geometry, args.labels.read_bytes(), shape, args.spacing)
    print("Native ORANGE geometry ready", shape, args.spacing)


if __name__ == "__main__":
    main()
