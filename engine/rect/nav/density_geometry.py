"""CT-v3 tagged geometry. Existing v1 and v2 writers stay byte-identical."""
from __future__ import annotations

import math
from pathlib import Path

from rect import rect_input_native as native
from .overlay import MARKER, GENERIC, NATIVE_WRITER_SHA, require, sha

DENSITY = 0x400


def needs_v3(geom):
    """The v2 locator can cross an outer face into an adjacent row."""
    return any((n*h)/n != h for n,h in zip(
        geom["shape"],native.native_half(geom["shape"],geom["spacing_mm"])))


def volumes(count):
    require(type(count) is int and 5<=count<=256, "invalid CT medium count")
    return (*native.LEAVES, *(f"DensityCell{i}" for i in range(5,count)))


def geometry_bytes(labels, shape, spacing_mm, count):
    """IDs are unsigned bytes. ORANGE daughter IDs are decimal 2..257."""
    require(sha(Path(native.__file__))==NATIVE_WRITER_SHA,"unverified native CT primitives")
    names = volumes(count)
    shape, spacing = native._dimensions(shape), native._spacing(spacing_mm)
    data = memoryview(labels)
    require(data.c_contiguous and data.itemsize==1 and data.format=="B"
            and data.shape in ((math.prod(shape),),tuple(shape)), "expected XYZ byte grid")
    values = data.cast("B")
    require(max(values)<count, "material absent from CT density table")
    half = native.native_half(shape, spacing)
    world = native._world(half)
    world["volumes"][0]["flags"] |= MARKER | GENERIC | DENSITY
    edges = [native._edges(shape[a],half[a]) for a in range(3)]
    for axis,h in zip(edges,half):
        axis[0],axis[-1] = -h,h
    rect = native._json(dict(_type="rectarray", md=dict(name="phantom"),
                             x=edges[0],y=edges[1],z=edges[2]))
    lookup = [str(i+2).encode("ascii") for i in range(count)]
    stride = 1<<17
    daughters = b",".join(b",".join(lookup[v] for v in values[k:k+stride])
                          for k in range(0,len(values),stride))
    leaves = b",".join(native._json(native._leaf(n,half)) for n in names)
    return b"".join((b'{"_format":"ORANGE","_version":0,"_units":"cgs","universes":[',
                    native._json(world),b",",rect[:-1],b',"daughters":[',daughters,
                    b'],"translations":[',b"0,0,0,"*(len(values)-1),b"0,0,0]},",leaves,b"]}\n"))


FIXTURES = (
    (8, (7,5,4), (.1,.125,.25)),
    (37, (13,9,11), (1.4,.9,3.)),
    (256, (11,9,7), (1.2,2.,2.5)),
)


def fixture(count, shape, spacing):
    ids = bytes(i % count for i in range(math.prod(shape)))
    return geometry_bytes(ids, shape, spacing, count)


def verify_receipt(rows, need):
    import hashlib
    message = "多密度导航几何记录缺失或复算不一致。"
    need(type(rows) is list and len(rows)==len(FIXTURES), message)
    for row, (count,shape,spacing) in zip(rows,FIXTURES):
        check = row.get("result", {})
        need(row.get("count")==count and
             row.get("tagged_sha256")==hashlib.sha256(fixture(count,shape,spacing)).hexdigest() and
             check.get("shape")==list(shape) and check.get("spacing_mm")==list(spacing) and
             check.get("centres")==math.prod(shape) and check.get("face_ties")==6 and
             check.get("columns")==3 and check.get("oblique")==8 and
             all(0<=check.get(k,1)<1.e-9 for k in ("max_safety_error_cm","max_step_error_cm",
                  "max_oblique_extra_error_cm")) and 0<=check.get("max_edge_error_cm",1)<1.e-13,
             message)
