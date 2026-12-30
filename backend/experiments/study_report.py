"""Three linked views of the CT and independently bounded scored field.

Each slice is anchored to a physical dose cell centre. The nearest native
CT slice supplies anatomy. Only the display may sample down large planes.
Raw arrays and statistical summaries are always at their recorded pitches.
"""
from __future__ import annotations

from base64 import b64encode
import hashlib
import re
import zlib

import numpy as np

import calibration
import display
import ui
import settings as st
import study_regions

LIMIT=448
BUDGET=24*1024*1024


def indices(shape,limit=LIMIT):
    return [np.rint(np.linspace(0,n-1,min(n,limit))).astype(int) for n in shape]


class Images:
    def __init__(self,root,cases,record):
        cfg=record["config"]
        self.record=record
        self.digest=hashlib.sha256(st.canonical(record)).hexdigest()
        self.g=record["geometry"]
        self.spec=record["grid"]
        self.shape=tuple(self.spec["shape"])
        self.native=tuple(self.g["shape"])
        self.edges,self.axes=study_regions.cell_axes(self.spec)
        self.ids=indices(self.shape)
        self.ct_ids=indices(self.native)
        # Only the offline copy needs small previews. Bound the live texture,
        # but sample probes, profiles and DVHs from the original grids.
        self.detail_ids=indices(self.shape,1280)
        self.detail_ct=indices(self.native,1280)
        self.points=cfg["points"]
        self.dose=[display._memmap(root/(arm+".f32"),"<f4",self.shape,"剂量图")
                   for arm in st.modes(cfg)]
        self.case=case=cases/cfg["case_id"]
        self.meta=st.read(case/"case.json")
        self.sha=st.sha(case/"case.json")
        self.scan=display._memmap(case/"scan.i16","<i2",self.native,"原始 CT")
        self.material=display._memmap(case/"ct-material.u8","u1",self.native,"材料网格")
        if self.meta.get("calibration"):
            self.hu=display._memmap(case/calibration.HU_FILE,"<f4",self.native,"标定原始 HU")
        else:self.hu=self.scan
        self.mask=np.memmap(case/"gtv.bits",dtype="u1",mode="r")

    def bytes(self,axis,cell,*,detail=False):
        a=display.NORMAL[axis]
        st.check(type(cell) is int and 0<=cell<self.shape[a],"计分切片编号无效。")
        center=self.axes[a][cell]
        native_cell=int(np.clip(np.floor((center+self.g["half_mm"][a])/self.g["spacing_mm"][a]),
                                0,self.native[a]-1))
        ct=list(self.detail_ct if detail else self.ct_ids)
        ct[a]=[native_cell]
        ijk=np.ix_(*ct)
        linear=np.ravel_multi_index(ijk,self.native)
        selected=list(self.detail_ids if detail else self.ids)
        selected[a]=[cell]
        def plane(arr):
            return arr.squeeze(axis=a).T
        data=bytearray()
        for array in self.dose:
            data.extend(plane(array[np.ix_(*selected)]).tobytes())
        data.extend(plane(self.hu[ijk]).astype("<f4").tobytes())
        target=(self.mask[linear//8]>>(linear%8))&1
        data.extend(plane(target).astype("u1").tobytes())
        return zlib.compress(data,3)

    def raw(self,axis,cell):
        """Lossless dose comparison planes, aligned with the legacy viewer."""
        a=display.NORMAL[axis]
        st.check(type(cell) is int and 0<=cell<self.shape[a],"计分切片编号无效。")
        st.check(np.prod(self.shape,dtype="i8")//self.shape[a]<=8_000_000,
                 "整张原始剂量切片过大，请使用报告中的分辨率受限预览。")
        ct=[]
        for i,centers in enumerate(self.axes):
            if i==a:centers=centers[cell:cell+1]
            idx=np.floor((centers+self.g["half_mm"][i])/self.g["spacing_mm"][i])
            ct.append(np.clip(idx,0,self.native[i]-1).astype(int))
        ix=np.ix_(*ct)
        linear=np.ravel_multi_index(ix,self.native)
        target=(self.mask[linear//8]>>(linear%8))&1
        def plane(arr):
            values=arr.squeeze(axis=a).T
            return values if a==2 else values[::-1]
        parts=[plane(self.scan[ix]).tobytes(),plane(self.material[ix]).tobytes(),
               plane(target).astype("u1").tobytes()]
        sel=[slice(None)]*3
        sel[a]=slice(cell,cell+1)
        parts.extend(plane(arm[tuple(sel)]).tobytes() for arm in self.dose)
        return zlib.compress(b"".join(parts),2)

    def embed(self,*,live=False):
        data={}
        stored={}
        initial=[]
        used=0
        point=next((p for p in self.points if all(lo<=v<hi for v,(lo,hi) in
                    zip(p,self.spec["bounds_rel_mm"]))),None)
        pools={}
        for a,axis in enumerate(("yz","xz","xy")):
            vals=self.axes[a]
            n=len(vals)
            anchor=int(np.argmin(np.abs(vals-point[a]))) if point is not None else n//2
            initial.append(anchor)
            cells=[anchor,n//2]
            cells.extend(int(np.argmin(np.abs(vals-p[a]))) for p in self.points)
            cells.extend(np.rint(np.linspace(0,n-1,min(n,16))).astype(int).tolist())
            pools[axis]=list(dict.fromkeys(cells+list(range(n))[:128]))
            stored[axis]=[]
        # Prioritise the three anchors, then one more plane per view at a time.
        for i in range(0 if live else max(map(len,pools.values()))):
            for axis,items in pools.items():
                if i>=len(items):continue
                k=items[i]
                encoded=b64encode(self.bytes(axis,k)).decode("ascii")
                if i and used+len(encoded)>BUDGET:continue
                used+=len(encoded)
                data[f"{axis}/{k}"]=encoded
                stored[axis].append(k)
            if used>=BUDGET*.998:break
        # Optional native GTV bits for physical outlines on the two reconstructed
        # planes. Never derive a new planning mask from preview samples.
        roi=None
        if self.mask.nbytes<=32*1024**2:
            compressed=zlib.compress(self.mask,3)
            if len(compressed)<=3*1024**2:roi=b64encode(compressed).decode("ascii")
        return dict(initial=initial,gtv=roi,ct=[a.tolist() for a in self.ct_ids],
                    digest=self.digest,live=live,detail_ids=[a.tolist() for a in self.detail_ids],
                    detail_ct=[a.tolist() for a in self.detail_ct],
                    ids=[a.tolist() for a in self.ids],data=data,
                    stored={key:sorted(values) for key,values in stored.items()})


def fields(root,cases,record,*,live_images=None):
    import study_job
    import study_profiles
    frames=(live_images or Images(root,cases,record)).embed(live=live_images is not None)
    plan=record["config"].get("plan")
    profiles=record.get("profiles") or study_profiles.from_archive(root,record)
    review=None
    if plan is not None:
        import layout_design
        context=layout_design.Context(cases/record["config"]["case_id"])
        # Inspect the immutable submitted layout, even if later versions exist.
        review=context.require(plan)
    return dict(EXTRA=display.pack(profiles if "profiles" not in record else None),
                LINECSV=b64encode(study_profiles.csv_bytes(profiles)).decode("ascii"),
                LAYOUT=display.pack(review),
                RECORD=b64encode(st.canonical(record)).decode("ascii"),
                PLAN=b64encode(st.canonical(plan)).decode("ascii"),FRAMES=display.pack(frames),
                CSV=display.pack(b64encode(study_job.table_bytes(record)).decode("ascii")))


def render(data=None):
    # A live comparison loads the same fields after archive verification. The
    # initial HTML contains no case data and paints immediately on a cold start.
    body=ui.read("study.html")
    values=data or dict.fromkeys(("EXTRA","LINECSV","LAYOUT","RECORD","PLAN","FRAMES","CSV"),"")
    values=dict(values,PROFILEJS="\n".join(ui.read(p) for p in
                ("ct-contours.js","dose-overlay.js","dose-profiles.js","rt-dose.js",
                 "beam-paths.js","beam-fraction.js","beam-coverage.js","beam-screen.js",
                 "report-analysis.js","report-viewport.js","report-compare.js")),
                CSS=ui.read("study.css"),JS=ui.read("study.js"))
    def replace(m):return values[m.group(1)]
    body=re.sub(r"@@([A-Z]+)@@",replace,body)
    st.check(not re.search(r"<(?:iframe|embed|object)\b|<script\b[^>]*\bsrc=",body,re.I),
             "计分报告包含外部引用。")
    return body.encode("utf8")


def make(root,cases,record):
    return render(fields(root,cases,record))
