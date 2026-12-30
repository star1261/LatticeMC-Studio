"""Optional user-supplied HU to mass-density calibration for native CT.

Composition and calibrated density have distinct maps. Keep the standard five
composition slots stable for legacy reports. Extra medium IDs select a density
bin *within* one composition and use a mass-preserving representative. Nothing
in this module supplies an implicit scanner calibration.
"""
from __future__ import annotations

import csv
import hashlib
import io
import math
from pathlib import Path

import settings as st

BASE = (.00120479, 1., .30, 1.03, 1.92)
CAPACITY = 256  # unsigned-byte CT material index
HU_FILE = "ct-hu.f32"
MEDIUM_FILE = "ct-media.u8"
TABLE_FILE = "ct-densities.txt"
FILES = (HU_FILE, MEDIUM_FILE, TABLE_FILE)
check = st.check


def finite(x):
    return type(x) in (float, int) and math.isfinite(x)


def validate_curve(points, width):
    check(type(points) is list and len(points)>=2 and all(
        type(p) is list and len(p)==2 and all(finite(v) for v in p)
        and p[1]>0 for p in points), "标定表需要至少两个有限 CT 值和相应的正密度。")
    check(all(a[0]<b[0] and a[1]<=b[1] for a,b in zip(points,points[1:])),
          "标定表的 HU 应严格递增，密度不得下降。")
    check(finite(width) and width>0 and points[-1][1]/width < 2**50,
          "密度分档宽度须为有限正数，并可用双精度数表示。")


def read_csv(file, width):
    file = Path(file)
    check(file.is_file() and not file.is_symlink(), "请提供本机 CSV 标定文件。")
    raw = file.read_bytes()
    try:
        rows = csv.reader(io.StringIO(raw.decode("utf-8-sig")), strict=True)
        header = [v.strip().casefold() for v in next(rows)]
        check(header == ["hu","density_g_cm3"], "标定 CSV 的首行应为 HU,density_g_cm3。")
        points = [[float(v) for v in row] for row in rows if row]
    except (StopIteration, csv.Error, UnicodeError, ValueError) as exc:
        raise ValueError("无法读取标定 CSV，应为 UTF-8 的 HU,density_g_cm3 两列数字。") from exc
    validate_curve(points, width)
    return dict(points=points, width_g_cm3=width, source_sha256=hashlib.sha256(raw).hexdigest())


def table_text(data):
    """Count followed by index, composition, density in g/cm³. ASCII, locale free."""
    table = data["table"]
    check(len(BASE)<=len(table)<=CAPACITY, "密度分档数量超出字节索引范围。")
    lines = [str(len(table))]
    for i,row in enumerate(table):
        code,rho = row["tissue"], row["density"]
        check(type(code) is int and 0<=code<len(BASE) and finite(rho) and rho>0 and
              (i>=len(BASE) or (code==i and rho==BASE[i])), "材料组成或密度索引异常。")
        lines.append(f"{i} {code} {rho:.17g}")
    return ("\n".join(lines)+"\n").encode("ascii")


def discretize(intensity, tissue, curve):
    """Two deterministic passes bounded by one million cells per working slab."""
    import numpy as np
    points, width = curve["points"],curve["width_g_cm3"]
    validate_curve(points,width)
    hu, base = np.asarray(intensity), np.asarray(tissue)
    check(hu.shape==base.shape and hu.size>0 and hu.dtype==np.dtype("<f4")
          and base.dtype==np.uint8 and int(base.max())<len(BASE)
          and hu.flags.c_contiguous and base.flags.c_contiguous,
          "原始 CT 强度或组织编号的尺寸与存储格式不一致。")
    axis, knots = np.asarray(points,dtype="f8").T
    lo,hi = float(hu.min()),float(hu.max())
    check(axis[0]<=lo<=hi<=axis[-1],
          f"标定表未覆盖当前 CT 的完整范围 {lo:g} 至 {hi:g} HU，未外推。")

    def chunks():
        for offset in range(0, hu.size, 1<<20):
            section = slice(offset,offset+(1<<20))
            rho = np.interp(hu.reshape(-1)[section],axis,knots)
            check(np.isfinite(rho).all() and float(rho.min())>0, "标定密度无效。")
            number = np.floor(rho/width).astype("i8")
            key = number*len(BASE)+base.reshape(-1)[section]
            yield section, rho, key

    sums = {}
    raw_sums = []
    for _,rho,key in chunks():
        raw_sums.append(float(rho.sum(dtype="f8")))
        codes, first, inv, counts = np.unique(key,return_index=True,return_inverse=True,return_counts=True)
        check(len(codes)<=CAPACITY, "当前密度分档超过 256 个材料编号，请调大分档宽度。")
        # Subtract an observed density before summation. For a uniform
        # bin this gives exact zero residuals even for millions of cells.
        reference = rho[first]
        weights = reference*counts + np.bincount(inv.ravel(),weights=rho-reference[inv.ravel()])
        for code,n,weight in zip(codes,counts,weights):
            row = sums.setdefault(int(code),[0,[]])
            row[0] += int(n)
            row[1].append(float(weight))
        check(len(sums)<=CAPACITY, "当前密度分档超过 256 个材料编号，请调大分档宽度。")
    table = [dict(tissue=i, density=x, voxels=0) for i,x in enumerate(BASE)]
    labels = sorted(sums)
    mapping = []
    for code in labels:
        n,weights = sums[code]
        tissue_id = code % len(BASE)
        density = math.fsum(weights) / n
        if math.isclose(density,BASE[tissue_id],rel_tol=1.e-12):
            i = tissue_id
        else:
            i = len(table)
            table.append(dict(tissue=tissue_id, density=density, voxels=0))
        table[i]["voxels"] += n
        mapping.append(i)
    check(len(table)<=CAPACITY, f"含五个基础材料在内共需 {len(table)} 个材料编号，"
          "超过 256 个，请调大分档宽度。")
    density_lut = np.asarray([r["density"] for r in table])
    id_lut = np.asarray(mapping,dtype="u1")
    output = np.empty(hu.size, dtype="u1")
    error_max = 0.
    error_sum = []
    for section,rho,key in chunks():
        ids = id_lut[np.searchsorted(labels,key)]
        output[section] = ids
        error = np.abs(density_lut[ids]-rho)
        error_max = max(error_max,float(error.max()))
        error_sum.append(float(error.sum()))
    total = math.fsum(raw_sums)
    effective = math.fsum(row["voxels"]*row["density"] for row in table)
    check(math.isclose(total,effective,rel_tol=2.e-12) and
          error_max <= width+max(knots)*2.e-10, "密度分档后的质量或误差超出允许范围。")
    return output.reshape(hu.shape),dict(schema=1,curve=curve,table=table,hu_range=[lo,hi],
            max_abs_g_cm3=error_max,mean_abs_g_cm3=math.fsum(error_sum)/hu.size,
            requested_density_sum=total,effective_density_sum=effective)


def save(directory, intensity, tissue, curve):
    ids, data = discretize(intensity,tissue,curve)
    for name,source in ((HU_FILE,intensity),(MEDIUM_FILE,ids)):
        with (directory/name).open("xb") as f:
            source.tofile(f)
    st.write(directory/TABLE_FILE,table_text(data))
    data["hashes"] = {name:st.sha(directory/name) for name in FILES}
    return data


def check_inputs(directory, data, count):
    check(data.get("schema")==1 and set(data["hashes"])==set(FILES), "密度标定记录不完整。")
    for name,size in ((MEDIUM_FILE,count),(HU_FILE,count*4),(TABLE_FILE,None)):
        file = directory/name
        check(not file.is_symlink() and file.is_file() and (size is None or file.stat().st_size==size)
              and st.sha(file)==data["hashes"][name], "密度标定原始强度、材料索引或密度表发生变化。")
    check((directory/TABLE_FILE).read_bytes()==table_text(data), "密度表与标定记录不一致。")


def transport_inputs(directory, data, tissue):
    """WSL preflight uses only the Python standard library."""
    from collections import Counter
    check_inputs(directory,data,len(tissue))
    validate_curve(data["curve"]["points"],data["curve"]["width_g_cm3"])
    table=data["table"]
    ids=(directory/MEDIUM_FILE).read_bytes()
    lookup=bytes(row["tissue"] for row in table).ljust(CAPACITY,b"\xff")
    check(ids.translate(lookup)==tissue,"密度材料编号与原始组织编号不符。")
    counts=Counter(ids)
    check(all(type(row["voxels"]) is int and counts[i]==row["voxels"] for i,row in enumerate(table)),
          "密度分档体素计数不符。")
    return ids,table_text(data)


def verify(directory, data, tissue, preview, cuts, order):
    import numpy as np
    check_inputs(directory,data,tissue.size)
    hu = np.memmap(directory/HU_FILE,dtype="<f4",mode="r",shape=tissue.shape)
    expected = np.memmap(directory/MEDIUM_FILE,dtype="u1",mode="r",shape=tissue.shape)
    for i in range(0,tissue.size,1<<20):
        s = slice(i,i+(1<<20))
        values = hu.ravel()[s]
        check(np.array_equal(np.rint(values),preview.ravel()[s]) and
              np.array_equal(order[np.searchsorted(cuts,values,side="right")],tissue.ravel()[s]),
              "未舍入的 CT 强度、预览或组织分类不一致。")
    actual,model = discretize(hu,tissue,data["curve"])
    check(model=={k:v for k,v in data.items() if k!="hashes"} and np.array_equal(expected,actual),
          "标定表无法重建密度分档结果。")
