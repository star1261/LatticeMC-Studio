"""Local CT layout editor. Only identifiers and in-memory text cross the API."""
from __future__ import annotations

import base64
import csv
from copy import deepcopy
import io
import re
import threading
from types import SimpleNamespace
import zlib

import numpy as np
from scipy.ndimage import binary_erosion

import geometry as geo
import layout_design as design
import layout_model as lm
import layout_surface
import layout_store as store
import records
import settings as st
import structures

check=st.check


def context(app,key,*,browse=False):
    case=records.folder(app.cases,key,st.CASE_ID)
    entry=app.case(key)
    readonly=entry.get("read_only",False)
    check(browse or not readonly,"未找到 RTSTRUCT，当前仅可浏览 CT。")
    path=records.regular(case/("view.json" if readonly else "case.json"))
    check(st.sha(path)==entry["digest"],"病例摘要已改变，请重新载入。")
    if browse:
        meta=st.read(path)
        return SimpleNamespace(case=case,meta=meta,sha=entry["digest"],
                               g=geo.validate(meta["geometry"]) if readonly else geo.from_case(case,meta),
                               rows=[] if readonly else lm.targets(meta))
    return design.Context(case)


def restored(app,data):
    """Reacquire the exact saved JSON numbers after a browser JSON round trip.

    JavaScript can turn 1.0 into 1. Never replace a different snapshot or an
    invalid declared digest with the latest version.
    """
    if "plan" not in data:return data
    ctx=context(app,data["case_id"])
    p=ctx.validate(data["plan"])
    frozen=store.load(ctx,p["id"],p["revision"])
    check(frozen==p and data["plan_sha256"]==lm.digest(frozen),
          "方案与保存版本不同，请先在布球窗口保存修改。")
    return dict(data,plan=frozen)


def imported(ctx,plan,owner,text,system):
    check(type(owner) is int and 0<=owner<len(ctx.rows),"请选择要导入的靶区。")
    check(type(text) is str and 0<len(text)<=1_000_000 and
          system in ("fcsv","lps","relative"),"请指定球心格式并选择有效文件。")
    text=text.lstrip("\ufeff")
    labels={r["name"].casefold():r["index"] for r in ctx.rows}
    desc=None
    if system=="fcsv":
        systems=re.findall(r"(?im)^#[ \t]*CoordinateSystem[ \t]*=[ \t]*([^\r\n]*)",text)
        headers=re.findall(r"(?im)^#[ \t]*columns[ \t]*=[ \t]*([^\r\n]*)",text)
        check(len(systems)==1 and systems[0].strip()=="LPS" and len(headers)==1,
              "FCSV 需要明确的 LPS 坐标标识和列名。")
        cols=[s.strip().lower() for s in headers[0].split(",")]
        check(cols[:4]==["id","x","y","z"],"FCSV 的前四列应为 id,x,y,z。")
        desc=cols.index("desc") if "desc" in cols else None
    else:
        check(not re.search(r"(?im)^#.*CoordinateSystem",text),"含坐标系的文件请按 FCSV 读取。")
    new=deepcopy(ctx.validate(plan))
    added=0
    try:
        for i,row in enumerate(csv.reader(io.StringIO(text),strict=True),1):
            if not row or row[0].startswith("#"):continue
            target=owner
            if system=="fcsv":
                if desc is not None and len(row)>desc:
                    label=row[desc].strip()
                    if label[:4].upper()=="GTV=":
                        name=label[4:].strip().casefold()
                        check(name in labels,f"第 {i} 行指定了未导入的靶区。")
                        target=labels[name]
                values=row[1:4]
            else:
                values=row
                if not added and [k.strip().lower() for k in row[:3]]==["x","y","z"]:
                    check([k.strip().lower() for k in row]==
                          ["x","y","z","diameter_mm","beam_mm","weight"][:len(row)],
                          "请依次填写 x,y,z 以及可选的 diameter_mm,beam_mm,weight。")
                    continue
            check(3<=len(values)<=6,f"第 {i} 行需要三维球心坐标。")
            try:
                p=[float(x) for x in values[:3]]
                extras=[float(v) if v.strip() else None for v in values[3:]]
            except ValueError:
                raise ValueError(f"第 {i} 行的坐标、直径或权重无法识别。") from None
            if system!="relative":p=geo.lps_to_rel(ctx.g,p).tolist()
            d,beam,w=(extras+[None]*3)[:3]
            new["spheres"].append(lm.sphere(target,p,source="import",diameter=d,beam=beam,
                                           weight=1. if w is None else w))
            added+=1
            check(len(new["spheres"])<=lm.MAX_SPHERES,"导入后超过 64 球上限。")
    except csv.Error:
        raise ValueError("球心表的逗号或引号格式有误。") from None
    check(added,"没有读到球心，请核对列名及数据行。")
    return ctx.validate(new)


def encoded(data,dtype):
    raw=np.ascontiguousarray(data,dtype=dtype).tobytes()
    return base64.b64encode(zlib.compress(raw,2)).decode("ascii")


def _identity(path):
    s=records.regular(path).stat()
    return s.st_dev,s.st_ino,s.st_size,s.st_mtime_ns,s.st_ctime_ns


# Load modest CTs once in the editor. Larger scans keep the slice endpoint.
CACHE_BYTES = 256 * 1024 * 1024


class Slices:
    """Lazily read native HU and exact packed target membership at the crosshair."""
    def __init__(self,ctx):
        self.ctx=ctx
        self.shape=geo.shape(ctx.g)
        self.scan=ctx.case/"scan.i16"
        self.files=[(self.scan,ctx.meta["hashes"]["scan.i16"],geo.count(ctx.g)*2)]
        self.organs=[r for r in ctx.meta.get("structures",{}).get("items",[]) if r["role"]=="OAR"]
        for row in [*ctx.rows,*self.organs]:
            if "structures" in ctx.meta:
                p=structures.path(ctx.case,row["index"])
                sha=row["sha256"]
            else:
                p=ctx.case/"gtv.bits"
                sha=ctx.meta["hashes"]["gtv.bits"]
            self.files.append((p,sha,geo.mask_bytes(ctx.g)))
        self.stamps=self.identities()
        for p,sha,size in self.files:
            check(p.stat().st_size==size and st.sha(p)==sha,"CT 或轮廓摘要与导入记录不符。")
        self.check()
        self.hu=np.memmap(self.scan,mode="r",dtype="<i2",shape=self.shape)
        self.masks=[np.memmap(p,mode="r",dtype="u1") for p,_,_ in self.files[1:]]

    def identities(self):
        return [_identity(p) for p,_,_ in self.files]

    def check(self):
        check(self.stamps==self.identities(),"影像或轮廓在编辑期间发生变化，请重新核对病例。")

    def manifest(self):
        if sum(size for _,_,size in self.files)>CACHE_BYTES:return []
        return [dict(size=n,sha256=h) for _,h,n in self.files]

    def buffer(self,part):
        check(type(part) is int and 0<=part<len(self.manifest()),"没有此影像数据块。")
        self.check()
        array=self.hu if part==0 else self.masks[part-1]
        return memoryview(array).cast("B")

    def planes(self,index):
        check(type(index) is list and len(index)==3 and all(type(v) is int and 0<=v<n
              for v,n in zip(index,self.shape)),"所选切片超出 CT 范围。")
        self.check()
        planes=[]
        axes=[np.arange(n,dtype="i8") for n in self.shape]
        for a in (2,1,0):
            coords=list(axes)
            coords[a]=[index[a]]
            ix=np.ix_(*coords)
            hu=self.hu[ix].squeeze(axis=a).T
            x,y,z=ix
            offsets=((x*self.shape[1]+y)*self.shape[2]+z).squeeze(axis=a).T
            ids=offsets>>3
            shift=(offsets&7).astype("u1")
            bits=[encoded(np.packbits((m[ids]>>shift)&1,bitorder="little"),"u1") for m in self.masks]
            planes.append(dict(hu=encoded(hu,"<i2"),masks=bits))
        self.check()
        return dict(index=index,planes=planes)

    def target(self,index):
        mask=np.unpackbits(self.masks[index],bitorder="little",
                           count=geo.count(self.ctx.g)).reshape(self.shape)
        return design.Target(self.ctx.g,mask)

    def preview(self):
        self.check()
        targets=[]
        for i,row in enumerate(self.ctx.rows):
            t=self.target(i)
            targets.append(dict(name=row["name"],center=t.center,lo=t.lo,hi=t.hi))
            del t
        organs=[]
        for i,row in enumerate(self.organs,len(targets)):
            # Locate an occupied voxel, even for thin or concave structures.
            # No full byte-per-voxel organ masks in the first-slice path.
            m=self.masks[i]
            occupied=np.flatnonzero(m)
            center=None
            if occupied.size:
                j=int(occupied[occupied.size//2])
                byte=int(m[j])
                k=8*j+(byte&-byte).bit_length()-1
                voxel=np.unravel_index(k,self.shape)
                center=(np.array(self.ctx.g["first_center_rel_mm"])+geo.spacing(self.ctx.g)*voxel).tolist()
            organs.append(dict(name=row["name"],center=center))
        self.check()
        return dict(geometry=self.ctx.g,targets=targets,organs=organs,
                    unit=self.ctx.g.get("unit") or "未标注",volume=self.manifest())

    def scene(self):
        self.check()
        ctx=self.ctx
        first=np.array(ctx.g["first_center_rel_mm"])
        step=geo.spacing(ctx.g)

        def mesh(mask, axes, budget):
            centers = [first[i]+axis*step[i] for i, axis in enumerate(axes)]
            result = layout_surface.preview(mask, centers, step, budget=budget)
            if result is None:
                return None
            points, normals, faces = result
            return dict(points=encoded(points, "<f4"), normals=encoded(np.rint(normals*127), "i1"),
                        faces=encoded(faces, "<u4"))

        def cloud(mask,axes,budget):
            edge=mask&~binary_erosion(mask)
            indices=np.argwhere(edge)
            if len(indices)>budget:
                indices=indices[np.linspace(0,len(indices)-1,budget,dtype=int)]
            p=np.column_stack([axes[a][indices[:,a]] for a in range(3)])
            return encoded(first+p*step,"<f4")

        axes=[np.unique(np.rint(np.linspace(0,n-1,min(144,n))).astype(int)) for n in self.shape]
        coarse=self.hu[np.ix_(*axes)]
        tissue = coarse > -450
        body=cloud(tissue,axes,24000)
        skin=mesh(tissue,axes,39000)
        targets=[]
        for i,item in enumerate(ctx.rows):
            target=self.target(i)
            # Keep the full-resolution bounding box even for a tiny target.
            region=[]
            for a in range(3):
                lo=int(round((target.lo[a]+target.half[a])/step[a]))
                hi=int(round((target.hi[a]+target.half[a])/step[a]))
                region.append(np.unique(np.rint(np.linspace(lo,hi-1,min(hi-lo,144))).astype(int)))
            sample = target.mask[np.ix_(*region)]
            shape = cloud(sample, region, max(1000, 24000//len(ctx.rows)))
            surface = mesh(sample, region, max(900, 31000//len(ctx.rows)))
            targets.append(dict(name=item["name"],center=target.center,lo=target.lo,hi=target.hi,
                                cloud=shape,surface=surface))
            del target
        self.check()
        return dict(targets=targets,body=body,skin=skin,threshold=-450,geometry=ctx.g,volume=self.manifest())


# At most one read-only set of memory maps, per local workbench.
_VIEW_LOCK=threading.Lock()
_SCREEN_LOCK=threading.Lock()


def view(app,ctx,index=None,*,part=None,preview=False):
    with _VIEW_LOCK:
        cache=getattr(app,"layout_slices",None)
        if cache is None or cache.ctx.case!=ctx.case or cache.ctx.sha!=ctx.sha:
            cache=app.layout_slices=Slices(ctx)
    if part is not None:return cache.buffer(part)
    if preview:return cache.preview()
    # Immutable memory maps remain valid for in-flight reads. A slow surface
    # reconstruction must never hold the lock needed for scrolling.
    return cache.scene() if index is None else cache.planes(index)


def action(app,data):
    op=data.get("action")
    args={"new":(),"load":("id","revision"),"catalog":(),"scene":(),"preview":(),"slices":("index",),
          "inspect":("plan",),"screen":("plan","grid"),"save":("plan",),"copy":("plan","name"),
          "generate":("plan","owner"),"import":("plan","owner","text","system")}
    check(type(op) is str and op in args and set(data)=={"case_id","action",*args[op]},
          "布球请求参数有误。")
    browse=op in ("preview","scene","slices")
    if not browse:
        check(not getattr(app,"active",None) and not getattr(getattr(app,"experiments",None),"key",None),
              "计算中仅可浏览 CT。")
    if op in ("screen","generate","import","save","copy"):
        check(not getattr(getattr(app,"influence",None),"busy",False),"权重筛选中，请先等待完成或停止。")
    if op=="screen":
        import beam_research
        check(_SCREEN_LOCK.acquire(blocking=False),"已有路径筛选在运行，请稍后重试。")
        try:
            ctx=context(app,data["case_id"])
            ctx.require(data["plan"])
            return dict(ok=True,screen=beam_research.screen(data["plan"],ctx.g,data["grid"],editor=True))
        finally:
            _SCREEN_LOCK.release()
    ctx=context(app,data["case_id"],browse=browse)
    if op=="preview":return dict(ok=True,**view(app,ctx,preview=True))
    if op=="catalog":return dict(ok=True,items=store.catalog(ctx))
    if op=="scene":return dict(ok=True,**view(app,ctx))
    if op=="slices":
        check(data["index"] is not None,"请选择切片。")
        return dict(ok=True,**view(app,ctx,data["index"]))
    info=None
    if op=="new":
        plan=lm.initial(ctx.case.name,ctx.meta,ctx.sha)
    elif op=="load":
        plan=store.load(ctx,data["id"],data["revision"])
    else:
        plan=ctx.validate(data["plan"])
        if op=="generate":plan,info=ctx.generate(plan,data["owner"])
        if op=="import":plan=imported(ctx,plan,data["owner"],data["text"],data["system"])
        if op=="copy":
            check(type(data["name"]) is str,"请输入副本名称。")
            plan=store.save(ctx,plan,copy_as=data["name"])
        if op=="save":plan=store.save(ctx,plan)
    info=info or ctx.inspect(plan)
    return dict(ok=True,plan=plan,sha256=lm.digest(plan),review=info)
