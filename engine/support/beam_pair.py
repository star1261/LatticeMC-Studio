"""Read-only, self-contained comparison of coplanar and swept circular beams.

This tool is for regular rows of balls with a matched, native CT dose grid.
All coordinates are in mm relative to the CT centre. The original dose files
are never resampled, denoised or independently normalized.
"""
from __future__ import annotations

import argparse
import base64
import csv
import json
import math
from pathlib import Path
import sys
import zlib
import numpy as np

HOME=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(HOME))
import calibration
import settings as st
import records


def load(root):
    root=root.resolve()
    receipt=st.read(root/records.RECEIPT)
    st.check(receipt["id"]==root.name and st.read(root/"job.json")["state"]=="complete",
             "请选择已完成的任务。")
    for name in ("request.json","measurement.json","gpu.f32","profiles.csv"):
        st.check(st.sha(records.regular(root/name))==receipt["files"][name],"结果文件校验失败。")
    record=st.read(root/"measurement.json")
    cfg=record["config"]
    grid=record["grid"]
    st.check(cfg==st.read(root/"request.json") and "plan" in cfg and grid["full"]
             and grid["native"] and record["geometry"]["shape"]==grid["shape"]
             and "gpu" in record["devices"],"需要使用已保存方案和全域原生网格的 GPU 结果。")
    dose=np.memmap(root/"gpu.f32",mode="r",dtype="<f4",shape=tuple(grid["shape"]))
    st.check(dose.nbytes==(root/"gpu.f32").stat().st_size and np.min(dose)>=0
             and np.isfinite(np.max(dose)),"剂量文件无效。")
    return record,dose


def matched(a,b):
    ca,cb=a["config"],b["config"]
    pa,pb=ca["plan"],cb["plan"]
    st.check(a["grid"]==b["grid"] and a["geometry"]==b["geometry"] and a["units"]==b["units"]
             and pa["case_sha256"]==pb["case_sha256"] and ca["points"]==cb["points"]
             and all(pa[k]==pb[k] for k in ("targets","spheres","sampling"))
             and ca["flight"]==cb["flight"] and ca["spectrum"]==cb["spectrum"]
             and all(pa["beam"][k]==pb["beam"][k] for k in ("linked","diameter_mm","fluence","spectrum","preset")),
             "CT、网格、能谱、球位、束径、统计范围或追踪方式不同。")
    st.check(pa["beam"]["mode"]=="preset" and pb["beam"]["mode"]=="sweep",
             "左侧需为旧版 24 方向，右侧需为连续弧。")


def transect(fields,axes,points,lo,hi,layer):
    """Pool samples before taking each median. Do not pool the ratios."""
    x,y,z=axes
    ix=np.flatnonzero((np.abs(x)>=lo)&(np.abs(x)<=hi))
    rows=np.unique(points[:,1])
    st.check(len(ix)>1 and len(rows)>1 and 0<lo<hi and lo>max(abs(points[:,0])),
             "请指定球心排列外侧的左右取样区。")
    def nearest(vals):
        # Keep exact half-cell ties consistent with the original audit.
        return np.rint((vals-y[0])/(y[1]-y[0])).astype(int).clip(0,len(y)-1)
    center=nearest(rows)
    between=nearest((rows[1:]+rows[:-1])/2)
    st.check(len(np.unique(np.r_[center,between]))==len(rows)*2-1,"球排或带间中线落入相同体素。")
    iy=np.flatnonzero((y>=rows.min()-18)&(y<=rows.max()+18))
    def values(a):
        p=a[ix,:,layer]
        u=float(np.median(p[:,center].astype(float)))
        v=float(np.median(p[:,between].astype(float)))
        return dict(on=u,off=v,ratio=u/v if v else None,
                    line=np.median(p[:,iy].astype(float),axis=0).tolist())
    return dict(axis=y[iy].tolist(),on=y[center].tolist(),off=y[between].tolist(),
                count=len(ix),samples=[values(dose) for dose in fields])


def summary(root,m):
    cfg=m["config"]
    points=np.array(cfg["points"])
    # Axis-aligned nearest neighbours of equal spacing only.
    stats=[[] for _ in range(3)]
    with (root/"profiles.csv").open(encoding="utf-8-sig",newline="") as f:
        for r in csv.DictReader(f):
            if r["engine"]!="gpu" or r["state"]!="ok" or not r["pvdr"]:continue
            a,b=(points[int(r[k])-1] for k in ("ball_a","ball_b"))
            delta=np.abs(a-b)
            if np.count_nonzero(delta>1e-6)==1 and math.isclose(np.max(delta),26,abs_tol=1e-6):
                stats[int(delta.argmax())].append(float(r["pvdr"]))
    roi=[]
    for r in m["locations"]:
        if (r["role"] in ("GTV","OAR") or (r["role"]=="group" and r["owner"] is None
                and r["kind"] in ("core","midpoint"))) and r["stats"]:
            item=r["stats"]["gpu"]
            roi.append([r["label"],item["mean"],item["rse"],r.get("coverage")])
    return dict(photons=m["status"]["photons"],roi=roi,arcs=cfg["plan"]["beam"].get("arcs",[]),
                pvdr=[[len(v),float(np.median(v)) if v else None] for v in stats])


def build(roots,anchor,strip,output):
    (a,old),(b,new)=map(load,roots)
    matched(a,b)
    cfg=a["config"]
    case=records.folder(roots[0].resolve().parent.parent/"cases",cfg["case_id"],st.CASE_ID)
    st.check(st.sha(case/"case.json")==cfg["plan"]["case_sha256"],"原病例已改变。")
    meta=st.read(case/"case.json")
    hu=calibration.HU_FILE if meta.get("calibration") else "scan.i16"
    for f in (hu,"gtv.bits"):
        st.check(st.sha(case/f)==meta["hashes"][f],"CT 或轮廓已改变。")
    scan=np.memmap(case/hu,mode="r",dtype="<i2" if hu=="scan.i16" else "<f4",shape=old.shape)
    mask=np.memmap(case/"gtv.bits",mode="r",dtype="u1")
    fields=(old,new)
    points=np.array(cfg["points"])
    g=a["geometry"]
    step=g["spacing_mm"]
    axes=[start+s*np.arange(n) for start,s,n in zip(g["first_center_rel_mm"],step,old.shape)]
    ids=[k-1 for k in anchor]
    st.check(all(2<=i<n-2 for i,n in zip(ids,old.shape)),"定位点两侧各需至少两层。")
    data=dict(shape=list(old.shape),step=step,anchor=ids,strip=strip,
              max=max(float(np.max(x)) for x in fields),points=len(points),
              series=[summary(r,m) for r,m in zip(roots,(a,b))],planes={},stats=[])
    st.check(data["max"]>0 and [r[0] for r in data["series"][0]["roi"]]==
             [r[0] for r in data["series"][1]["roi"]],"剂量或结构无法比较。")
    for axis,(i,j,k) in dict(xy=(0,1,2),xz=(0,2,1),yz=(1,2,0)).items():
        for off in range(-2,3):
            fixed=ids[k]+off
            ix=[slice(None)]*3
            ix[k]=fixed
            def plane(arr):
                p=arr[tuple(ix)].T
                return p if k==2 else p[::-1]
            inds=[np.arange(n) if t!=k else np.array([fixed]) for t,n in enumerate(old.shape)]
            flat=np.ravel_multi_index(np.ix_(*inds),old.shape).squeeze(axis=k).T
            if k!=2:flat=flat[::-1]
            contour=((mask[flat//8]>>(flat%8))&1).astype('u1')
            parts=[plane(v).astype("<f4",copy=False).tobytes() for v in (scan,old,new)]
            raw=b"".join(parts)+contour.tobytes()
            data["planes"][axis+str(off)]=base64.b64encode(zlib.compress(raw,3)).decode("ascii")
            if k==2:data["stats"].append(transect(fields,axes,points,*strip,fixed))
    tpl=Path(__file__).with_suffix(".html").read_text(encoding="utf-8")
    overlay=(HOME/"ui/shared/dose-overlay.js").read_text(encoding="utf-8")
    payload=json.dumps(data,ensure_ascii=True,allow_nan=False,separators=(",",":")).replace("<",r"\u003c")
    page=tpl.replace("@@OVERLAY@@",overlay).replace("@@RESULT@@",payload)
    with output.open("xb") as out:out.write(page.encode("utf-8"))
    for i,row in enumerate(data["stats"]):
        print(anchor[2]+i-2,[[round(v[k],7) if v[k] is not None else None for k in ("on","off","ratio")]
                                for v in row["samples"]])
    for q in data["series"]:
        print(q["photons"],q["pvdr"])


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs",nargs=2,type=Path)
    parser.add_argument("--anchor",nargs=3,type=int,required=True,help="1-based X Y Z indices")
    parser.add_argument("--strip",nargs=2,type=float,required=True,help="lateral sampling bounds in mm")
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    build(args.runs,args.anchor,args.strip,args.output)
