"""Self-contained, pickle-free NumPy dose volume with true clipped LPS axes."""
from __future__ import annotations

import hashlib
import json
import math
import shutil
import zipfile

import numpy as np

import dosegrid
import records
import settings as st
import study_job
import study_regions


def axes(result):
    edges,centers=study_regions.cell_axes(result["grid"])
    origin=result["geometry"]["center_mm"]
    out={}
    for i,axis in enumerate("xyz"):
        out[axis+"_edges_mm"]=edges[i]+origin[i]
        out[axis+"_centers_mm"]=centers[i]+origin[i]
    return out


def write_maps(dest,job,result,receipt):
    st.check(result.get("schema")==study_job.SCHEMA,"此结果没有独立计分的空间描述。")
    cfg=result["config"]
    spec=result["grid"]
    shape=tuple(spec["shape"])
    coords=axes(result)
    files={f"dose_{arm}":(arm+".f32","<f4") for arm in st.modes(cfg)}
    files["mass_g"]=(study_job.MASS,"<f8")
    meta=dict(schema="lattice-dose-npz-1",job=job.name,plan_sha256=cfg.get("plan_sha256"),
              input_sha256=receipt["files"]["request.json"],units=result["units"],coordinates="LPS",
              order="XYZ, Z fastest",axes=["left","posterior","superior"],distance="mm",
              direction=spec["direction"],shape=shape,spacing_nominal_mm=spec["spacing_mm"],
              case_center_mm=result["geometry"]["center_mm"],geometry_sha256=spec["geometry_sha256"],
              full=spec["full"],native=spec["native"],outside="unscored",
              array_sha256={k:receipt["files"][v[0]] for k,v in files.items()})
    with zipfile.ZipFile(dest,"w",compression=zipfile.ZIP_STORED,allowZip64=True) as archive:
        for key,(name,dtype) in files.items():
            n=0
            sha=hashlib.sha256()
            with archive.open(key+".npy","w",force_zip64=True) as dst:
                np.lib.format.write_array_header_1_0(dst,dict(descr=dtype,fortran_order=False,shape=shape))
                with records.regular(job/name).open("rb") as src:
                    for block in iter(lambda:src.read(1024**2),b""):
                        sha.update(block)
                        n+=len(block)
                        dst.write(block)
            st.check(n==math.prod(shape)*np.dtype(dtype).itemsize and sha.hexdigest()==meta["array_sha256"][key],
                     "生成三维导出时原始文件发生改变。")
        coords["metadata"]=np.array(json.dumps(meta,ensure_ascii=False,allow_nan=False))
        for key,value in coords.items():
            with archive.open(key+".npy","w") as dst:
                np.lib.format.write_array(dst,value,allow_pickle=False)


def export(dest,job,cases):
    before=st.sha(records.regular(job/records.RECEIPT))
    result=records.verify(job,cases)
    st.check(result.get("schema")==study_job.SCHEMA,"仅支持独立计分的三维剂量结果。")
    spec=result["grid"]
    cost=(math.prod(spec["shape"])*(8+4*len(result["devices"]))+16*sum(spec["shape"])+1024**2)
    dosegrid.verify_capacity(cost,shutil.disk_usage(job).free,"导出临时空间")
    receipt=st.read(records.regular(job/records.RECEIPT))
    write_maps(dest,job,result,receipt)
    st.check(before==st.sha(records.regular(job/records.RECEIPT)),"生成三维导出时任务凭据发生改变。")
    return dest.tell()
