"""Audit transport and read dose to local medium from its deposited energy.

The dose grid follows the shared geometry contract (native CT grid or the
legacy 300 mm cube). Region estimators are mass-weighted. The integer labels
of an inhomogeneous phantom must come from transport itself.
"""
from __future__ import annotations
import csv
import io
import hashlib
import json
import math
from pathlib import Path
import re

import numpy as np

import anatomy
import calibration
from rect.nav import density_geometry
import geometry as geo
import paired
import structures
from anatomy import RHO, LABELS, NAMES
import settings as st
from settings import check, read, write, sha, columns, DOSE_FACTOR

# Legacy 300 mm / 1 mm grid.  Kept for reading old code paths and historical
# results; generic code takes its shape and voxel volume from the geometry.
SIZE=300
SHAPE=(SIZE,)*3
KINDS=("核心","内壳","外壳","近邻中点")
MASS=np.array(RHO,dtype="f8")

# CT navigator log markers of the two CT geometry paths (contract section 4).
NAV_OLD=dict(ct_navigator="studio-rect-1",ct_abi="5a100001",g4_box_safety="1")
NAV_GENERIC=dict(ct_navigator="studio-rect-2",ct_abi="5a100002",g4_box_safety="1")
NAV_INDEXED=dict(ct_navigator="studio-rect-3",ct_abi="5a100003",g4_box_safety="1")


def close(a,b,what,rtol=3.e-9,atol=1.e-10):
    check(np.shape(a)==np.shape(b) and np.all(np.isfinite(a)) and np.all(np.isfinite(b))
          and np.allclose(a,b,rtol=rtol,atol=atol),what)


def save_csv(path,rows):
    data=io.StringIO(newline="")
    f=csv.DictWriter(data,fieldnames=list(rows[0]),lineterminator="\n")
    f.writeheader()
    f.writerows(rows)
    write(path,data.getvalue().encode("utf-8-sig"))


def checked_case(parent,cfg):
    if cfg["phantom"]!="case":return None
    root=parent/cfg["case_id"]
    record=anatomy.verify(root)
    if "plan" in cfg:
        import layout_design
        layout_design.Context(root,record).require(cfg["plan"])
    else:
        check(record["points"]==cfg["points"],"晶格与影像摘要不一致。")
    return root


def generic(g):
    """True for the shared native / legacy-1mm CT path of the transport code."""
    return g.get("kind")==geo.KIND_NATIVE or (g.get("kind")==geo.KIND_LEGACY
                                              and g.get("legacy_pitch_mm")==1)


def expand_material(g,values):
    """Labels of the material grid repeated onto the dose grid (z fastest)."""
    labels=np.asarray(values,dtype="u1")
    check(labels.size==geo.material_count(g),"CT 材料网格尺寸不一致。")
    labels=labels.reshape(tuple(g["material"]["shape"]))
    for axis,repeat in enumerate(g["material"]["repeat"]):
        if repeat!=1:labels=np.repeat(labels,repeat,axis=axis)
    check(labels.shape==geo.shape(g),"材料网格与剂量网格不一致。")
    return np.ascontiguousarray(labels)


def geometry(cfg,case):
    """Return (labels on the dose grid, GTV mask or None, geometry object)."""
    if case is not None:
        g=geo.from_case(case)
        grid=expand_material(g,np.fromfile(case/"ct-material.u8",dtype="u1"))
        bits=np.fromfile(case/"gtv.bits",dtype="u1")
        check(bits.size==geo.mask_bytes(g),"靶区掩膜大小不正确。")
        region=np.unpackbits(bits,bitorder="little")[:geo.count(g)].reshape(geo.shape(g)).astype(bool)
    else:
        g=geo.make_legacy(1,[300,300,300])
        grid=np.ones(SHAPE,dtype="u1")
        if cfg["phantom"]=="layers":
            for k,z1,z2 in [(2,-80,-25),(3,-20,20),(4,25,65)]:
                grid[40:260,40:260,150+z1:150+z2]=k
        region=None
    return grid,region,g


class Density:
    """Bind transport medium IDs to densities. Keep tissue labels separate.

    Only materialize the requested slice or mask unless the independent
    overlap integration or the full structure analysis needs every cell.
    """
    def __init__(self,grid,case=None):
        self.ids=grid
        self.rho=MASS
        self.tissue=np.arange(len(MASS))
        self.model=read(case/"case.json").get("calibration") if case else None
        if self.model:
            table=self.model["table"]
            self.ids=np.memmap(case/calibration.MEDIUM_FILE,mode="r",dtype="u1",shape=grid.shape)
            self.rho=np.array([r["density"] for r in table],dtype="f8")
            self.tissue=np.array([r["tissue"] for r in table],dtype="u1")

    def __getitem__(self,key):
        return self.rho[self.ids[key]]

    def by_tissue(self,mev):
        if not self.model:
            return mev
        return np.bincount(self.tissue,weights=mev,minlength=5)


def slots(pts,labels,region,g,owners=None,density=None):
    if density is None:density=Density(labels)
    pts=np.asarray(pts,dtype="f8")
    geo.validate_points(g,pts,owners)
    volume=geo.voxel_volume(g)
    samples=[]
    for kind,a,b,mutual,center,rmin,rmax in geo.samples(pts,owners):
        ids=geo.ball_indices(g,center,rmin,rmax)
        mat=labels[ids]
        check(mat.size>0,"取样球没有可用体素，请检查该处 CT 网格间距与球心位置。")
        grams=float(np.sum(density[ids])*volume*1.e-3)
        metadata=dict(kind=kind,a=a+1,b=None if b is None else b+1,center=[float(v) for v in center],
               label=KINDS[kind]+(" "+str(a+1) if b is None else f" {a+1}–{b+1}"),
               mutual=bool(mutual),voxels=int(mat.size),grams=grams,
               in_gtv=None if region is None else float(region[ids].mean()),
               composition=np.bincount(mat,minlength=5).tolist())
        if owners is not None:
            metadata["target_index"]=owners[a]
        samples.append((metadata,ids))
    return samples


def line_values(log,start):
    items=[s for s in log.splitlines() if s.startswith(start)]
    check(len(items)==1,"缺少唯一的模拟记录　"+start)
    return dict(p.split("=",1) for p in items[0].split() if "=" in p)


def _phantom_bytes(g,raw):
    """Expected phantom.json bytes for the generic CT geometry path.

    The new writer helper is provided by verify-env.  Until it is installed
    the byte comparison is skipped (None); the old 3/6 mm path stays exact.
    """
    try:
        from rect.nav.overlay import geometry_bytes_native
    except (ImportError, AttributeError):
        return None
    return geometry_bytes_native(raw,list(geo.shape(g)),[float(v) for v in geo.spacing(g)])


def check_ct_geometry(folder,g,case=None,required=False):
    """Check <arm>/ct-geometry.json for the native / legacy-1mm CT path."""
    path=folder/"ct-geometry.json"
    if not path.exists():
        if required:
            check(False,"缺少原生网格几何记录，请重新创建任务。")
        return None
    check(not path.is_symlink() and path.is_file(),"运行几何记录不完整或存在链接。")
    data=read(path)
    check(isinstance(data,dict) and data.get("schema")==1
          and data.get("format")=="studio-ct-geometry-1","运行几何记录格式有误。")
    check(data.get("geometry_sha256")==geo.sha256(g) and data.get("geometry")==g,
          "运行几何记录与病例不一致。")
    if case is not None:
        check(data.get("case_digest")==sha(case/"case.json"),"运行几何记录与病例版本不一致。")
    return data


def _verify_phantom(path,source,material_sha,g,marker,bins,cache):
    """Only the expected writer output is memoized, never the observed file.

    A persistent CT job has one geometry. Hash all actual materials and
    phantom bytes on every field, even for a hard link to the same inode.
    The cache belongs to the live study, never to a patient or a file path.
    """
    key=(material_sha,geo.sha256(g),tuple(sorted(marker.items())),bins)
    expected=cache.get(key) if cache is not None else None
    if expected is None:
        raw=source.read_bytes()
        check(hashlib.sha256(raw).hexdigest()==material_sha,"生成几何核验值时 CT 材料发生变化。")
        if marker==NAV_INDEXED:
            body=density_geometry.geometry_bytes(raw,g["shape"],g["spacing_mm"],bins)
        else:
            body=_phantom_bytes(g,raw)
        if body is None:
            # Legacy offline checks can lack the writer. Live studies require it.
            check(cache is None,"缺少原生 CT 几何核验程序。")
            return
        expected=hashlib.sha256(body).hexdigest()
        del body
    check(path.is_file() and not path.is_symlink() and sha(path)==expected,
          "输运几何与导入的影像不匹配。")
    if cache is not None:
        cache.clear()
        cache[key]=expected


def _audit_materials_generic(folder,log,arm,case,g,meta,geometry_check=None):
    prefix="ct_"+arm+"_"
    count=line_values(log,prefix+"nx=")
    model=meta.get("calibration")
    source=case/(calibration.MEDIUM_FILE if model else "ct-material.u8")
    rows=model["table"] if model else None
    bins=len(rows) if model else 5
    if model:
        check((folder/calibration.TABLE_FILE).read_bytes()==calibration.table_text(model),
              "实际输运密度表与病例不符。")
    material_sha=sha(source)
    check(sha(folder/"ct-material.u8")==material_sha,"输运没有读取指定 CT 体素图。")
    check(all(int(count[prefix+k])==v for k,v in
              {"nx":geo.shape(g)[0],"ny":geo.shape(g)[1],"nz":geo.shape(g)[2],
               "copies":geo.material_count(g),"materials":bins}.items()),
          "输运没有读取指定 CT 体素图。")
    text=count.get(prefix+"spacing_mm","")
    try:
        spacing=[float(v) for v in text.split(",") if v!=""]
    except ValueError:
        spacing=[]
    check(len(spacing)==3 and all(math.isclose(a,b,rel_tol=1.e-9,abs_tol=1.e-9)
                                  for a,b in zip(spacing,geo.spacing(g))),
          "输运记录的三轴间距与病例不一致。")
    if arm=="cpu":
        check(count.get("ct_cpu_skip_equal")=="0","CPU 跳过了等材料边界。")
    else:
        marker=line_values(log,"ct_navigator=")
        # Historical v2 runs can still be audited from their original files.
        check(marker==NAV_INDEXED or (not model and marker==NAV_GENERIC),
              "未实际启用相应版本的 CT 专用导航。")
        _verify_phantom(folder/"phantom.json",source,material_sha,g,marker,bins,geometry_check)
        pairs=re.findall(r"^ct_medium=(\d+) label=(\w+) cells=(\d+)$",log,re.M)
        counts=[row["voxels"] for row in rows] if model else meta["material_counts"]
        check(len(pairs)==bins and tuple(name for k,name,n in pairs)==density_geometry.volumes(bins)
               and [int(k) for k,name,n in pairs]==list(range(bins)) and [int(n) for k,name,n in pairs]==counts,
               "CT 材料计数与输运记录不一致。")


def audit_materials(folder,log,config,arm,case,g,geometry_check=None):
    expected=2 if config["phantom"]=="water" else 5
    meta=read(case/"audit.json") if case is not None else {}
    indexed=meta.get("calibration")
    rho=[row["density"] for row in indexed["table"]] if indexed else RHO[:expected]
    expected=len(rho)
    names=NAMES[:expected]+tuple("StudioDensity"+str(i) for i in range(5,expected))
    details={}
    for model in (["g4","cel"] if arm=="gpu" else ["g4"]):
        pairs=re.findall(r"^material_"+model+r"=(\S+)\s+(\S+)\s+(\S+)$",log,re.M)
        check(len(pairs)==expected and {v[0] for v in pairs}==set(names),"材料表缺项或重复。")
        details[model]={key:[float(x),float(y)] for key,x,y in pairs}
        for k,name in enumerate(names):
            close(details[model][name][0],rho[k],"材料密度不符。")
            check(details[model][name][1]>0,"辐射长度无效。")
            if model=="cel":close(details[model][name][1],details["g4"][name][1],"辐射长度不匹配。",rtol=1.e-4)
        src="g4" if model=="g4" else "gpu"
        pairs=re.findall(r"^cut_"+src+r"=(\S+)\s+(\d+)\s+(\S+)\s+(\S+)$",log,re.M)
        cuts={(m,k):[float(a),float(b)] for m,k,a,b in pairs}
        check(len(cuts)==3*expected and all(cuts[n,str(i)][0]==.7 and cuts[n,str(i)][1]>0
              for n in names for i in range(3)),"产生截断不完整。")
        if model=="g4":baseline=cuts
        else:
            for k in cuts:close(cuts[k],baseline[k],"材料截断值有差异。")
    if case is not None:
        if generic(g):
            _audit_materials_generic(folder,log,arm,case,g,meta,geometry_check)
            return details
        pitch=meta["grid_mm"]
        prefix="ct_"+arm+"_"
        count=line_values(log,prefix+"n=")
        check(sha(folder/"ct-material.u8")==sha(case/"ct-material.u8") and
              all(int(count[prefix+k])==v for k,v in {"n":300//pitch,"pitch_mm":pitch,
                  "copies":meta["ct_cells"],"materials":5}.items()),"输运没有读取指定 CT 体素图。")
        if arm=="cpu":check(count["ct_cpu_skip_equal"]=="0","CPU 跳过了等材料边界。")
        else:
            from rect.nav.overlay import geometry_bytes
            check(line_values(log,"ct_navigator=")==NAV_OLD,"未实际启用 CT 专用导航。")
            check((folder/"phantom.json").read_bytes()==geometry_bytes((case/"ct-material.u8").read_bytes(),300//pitch),
                  "输运几何与导入的影像不匹配。")
            pairs=re.findall(r"^ct_medium=([0-4]) label=(\w+) cells=(\d+)$",log,re.M)
            check(len(pairs)==5 and [name for k,name,n in pairs]==["AirInsert","Water","LungInsert","SoftInsert","BoneInsert"]
                   and [int(k) for k,name,n in pairs]==list(range(5)) and [int(n) for k,name,n in pairs]==meta["material_counts"],
                   "CT 材料计数与输运记录不一致。")
    return details


GROUP_LAYOUT=("group_slots","sms","low_blocks","high_blocks")
FLIGHT_LAYOUT=GROUP_LAYOUT+("native_solver","neighbor_faces","different_faces","inverse_poisson",
                            "max_pitch_um")


def check_optical_geometry(flight,case,meta,spec):
    """Recompute the once-per-CT policy from original transport IDs, including density bins."""
    if "native_solver" not in flight:return
    expected=bool(spec["native"])
    if "max_pitch_um" in flight:
        check(flight["max_pitch_um"]==3000,"原生计分输运的间距限制不一致。")
        expected=expected and spec["full"] and all(0<d<=3.0 for d in spec["spacing_mm"])
    check(flight["native_solver"]==int(expected),"光子输运的适用范围与原始计分网格不一致。")
    if not expected:return
    table=case/(calibration.MEDIUM_FILE if meta.get("calibration") else "ct-material.u8")
    shape=tuple(spec["shape"])
    check(table.stat().st_size==math.prod(shape),"原生计分网格与材料分布的体素数不符。")
    labels=np.memmap(table,mode="r",dtype="u1",shape=shape)
    adjacent=mixed=0
    # Compare in slabs to bound memory, including at slab boundaries.
    for a in range(3):
        low=[slice(None)]*3
        high=low.copy()
        low[a]=slice(None,-1)
        high[a]=slice(1,None)
        x=labels[tuple(low)]
        y=labels[tuple(high)]
        adjacent+=x.size
        slab=max(1,(1<<20)//(shape[1]*shape[2]))
        for i in range(0,x.shape[0],slab):
            mixed+=int(np.count_nonzero(x[i:i+slab]!=y[i:i+slab]))
    check((adjacent,mixed)==(flight["neighbor_faces"],flight["different_faces"]),
          "跨材料输运记录与实际 CT 材料变化不一致。")


def no_grouped_evidence(log):
    return not any(marker in log for marker in ("ct_grouped=","ct_regrouped=","optical_integral=",
                                                      "optical_policy=","inverse_poisson="))


def add_flight_totals(totals,evidence):
    if totals:
        check(("optical_faces" in evidence)==("optical_faces" in totals)
              and ("max_pitch_um" in evidence)==("max_pitch_um" in totals)
              and ("native_solver" in evidence)==("native_solver" in totals),
              "同一任务各段采用了不同的光子输运算法。")
    for k,v in evidence.items():
        if k in FLIGHT_LAYOUT:
            check(totals.setdefault(k,v)==v,"同一任务各段的 GPU 调度设置不一致。")
        else:
            totals[k]=totals.get(k,0)+v


def hybrid_counts(log,*,grouped=False):
    """Read historical same-material runs or integral flights, including empty segments."""
    def counts(prefix,pattern):
        lines=[s for s in log.splitlines() if s.startswith(prefix)]
        row=re.fullmatch(pattern,lines[0]) if len(lines)==1 else None
        check(row is not None,"综合加速计数缺失、重复或格式有误。")
        return tuple(map(int,row.groups()))
    real,exits,nulls=counts("flight_mode=",
        r"flight_mode=hybrid wood_real=(\d+) wood_exit=(\d+) wood_null=(\d+)")
    soft,hits=counts("hybrid_soft=",r"hybrid_soft=(\d+) soft_hits=(\d+)")
    skipped,runs=counts("same_medium_steps=",
        r"same_medium_steps=(\d+) runs=(\d+) interfaces=0 checked=0")
    steps,choices=counts("gamma_port_steps=",
        r"gamma_port_steps=(\d+) gamma_port_choices=(\d+) invalid=0")
    counts("ct_accel=","ct_accel=fast-grouped" if grouped else "ct_accel=fast-hybrid")
    counts("ct_flight_test=",r"ct_flight_test=hybrid bytes=[1-9]\d*")
    check("walk_error=" not in log and "ct_flight_cache=" not in log and "ct_large=" not in log
          and 0<choices<=steps and real<=choices and 0<real+exits+soft<=steps
          and nulls<=100000*(real+exits) and hits<=soft and runs<=soft
          and runs<=skipped<=24*runs,"综合加速任务与实际计算不符。")
    result=dict(real=real,exits=exits,nulls=nulls,soft=soft,soft_hits=hits,
                same_steps=skipped,runs=runs,steps=steps)
    if grouped:
        # Require the signature on the independent launch summary as well.
        # Dropping either line must not silently turn a new run into an old one.
        integral="optical_integral=" in log
        signature=""
        if integral or "optical_policy=" in log or "inverse_poisson=" in log:
            if "optical_policy=2 " in log:
                native,adjacent,mixed=counts("optical_policy=",
                    r"optical_policy=2 max_pitch_um=3000 native=([01]) adjacent=(\d+) mixed=(\d+)")
                result["max_pitch_um"]=3000
            else:
                native,adjacent,mixed=counts("optical_policy=",
                    r"optical_policy=1 native=([01]) adjacent=(\d+) mixed=(\d+)")
            direct,=counts("inverse_poisson=",r"inverse_poisson=([01])")
            check(queue_version(log)==2 and native==direct and mixed<=adjacent<=6000000000
                  and (native or not adjacent) and integral==(adjacent>0 and 16*mixed>=adjacent),
                  "材料分布、光子输运与带电粒子抽样路径不匹配。")
            signature=" integral="+str(int(integral))
            result.update(native_solver=native,neighbor_faces=adjacent,different_faces=mixed,inverse_poisson=direct)
        slots,sms,lo,hi,bl,bh,iterations,low,high,charged=counts("ct_grouped=",
            r"ct_grouped=1 slots=(\d+) sms=(\d+) low_resident=(\d+) high_resident=(\d+) "
            r"low_blocks=(\d+) high_blocks=(\d+) steps=(\d+) low=(\d+) high=(\d+) charged=(\d+) errors=0"+signature)
        if integral:
            faces,changes,paths,changed,tiles=counts("optical_integral=",
                r"optical_integral=1 faces=(\d+) changes=(\d+) paths=(\d+) changed_paths=(\d+) "
                r"audited=0 full_tiles=(\d+) errors=0")
            check(not (runs or skipped)
                  and tiles<=paths<=soft and changed<=paths
                  and changed<=changes<=min(faces,8*changed)
                  and paths+47*tiles<=faces<=47*paths+tiles,
                  "跨材料光子输运的步数、材料切换或调度记录不符。")
            result.update(optical_faces=faces,material_changes=changes,optical_paths=paths,
                          changed_paths=changed,full_tiles=tiles)
        selected,=counts("ct_regrouped=",r"ct_regrouped=(\d+) bins=16 errors=0")
        charge=line_values(log,"charge_path=")
        bulk=line_values(log,"bulk_steps=")
        check(all(charge.get(k,"").isdecimal() for k in ("slots","charge_path","steps","selected"))
              and bulk.get("bulk_steps","").isdecimal(),"优化调度缺少粒子池计数。")
        check(slots in (98304,131072) and sms>0 and 1<=lo<=32 and 1<=hi<=32
              and bl==min(slots//128,sms*lo) and bh==min(slots//128,sms*hi)
              and slots==int(charge["slots"]) and int(charge["charge_path"])==6
              and iterations==int(charge["steps"])>0
              and selected==int(charge["selected"])==charged>0
              and low>=soft and high>=real+exits and steps<=low+high
              and low+high+charged==int(bulk["bulk_steps"])<=slots*iterations,
              "GPU 分组调度的容量、工作量或线程块记录不符。")
        result.update(group_slots=slots,sms=sms,low_blocks=bl,high_blocks=bh,
                      low_visits=low,high_visits=high,charged_visits=charged,group_iterations=iterations)
    else:
        check(no_grouped_evidence(log),"原始综合加速记录含有额外的调度凭据。")
    return result


def photon_flight(cfg,log):
    # Require a single marker from the actual CUDA action, never infer execution
    # solely from the request or from the presence of a dose file.
    lines=[s for s in log.splitlines() if s.startswith("flight_mode=")]
    check(len(lines)==1,"缺少唯一的 GPU 光子追踪模式记录。")
    mode=st.flight(cfg)
    if mode in ("hybrid","grouped"):
        return dict(mode=mode,**hybrid_counts(log,grouped=mode=="grouped"))
    check(no_grouped_evidence(log),"实际 GPU 调度与任务不符。")
    check("hybrid_soft=" not in log,"其他追踪模式包含综合加速计数。")
    if mode in ("standard","walk"):
        check(lines==["flight_mode=standard"],"实际计算模式与标准 GPU 请求不符。")
        if mode=="walk":
            check(line_values(log,"ct_accel=")["ct_accel"]=="fast-walk"
                  and line_values(log,"ct_flight_test=")["ct_flight_test"]=="walk",
                  "缺少同材料加速凭据。")
        return dict(mode=mode)
    match=re.fullmatch(r"flight_mode=woodcock wood_real=(\d+) wood_exit=(\d+) wood_null=(\d+)",lines[0])
    check(mode=="woodcock" and match is not None and int(match[1])>0,
          "Woodcock 未执行或未观察到真实碰撞，不能保存为加速结果。")
    return dict(mode=mode,real=int(match[1]),exits=int(match[2]),nulls=int(match[3]))


def check_pool(log,series,control,owners,photons,blocks):
    """Verify a complete physical transport and the logical scores it owns."""
    mode=line_values(log,"pool_width=")
    bulk=line_values(log,"bulk_steps=")
    spec=line_values(log,"mode=")
    width,slots,rng=(int(mode[k]) for k in ("pool_width","slots","history_rng"))
    charge=line_values(log,"charge_path=")
    check(2<=blocks<=3 and width in (1,blocks) and len(owners)==blocks==int(mode["blocks"])
          and rng in (0,1) and (width>1 or rng) and 0<photons==int(bulk["generated"])
          and photons%blocks==0 and int(bulk["events"])==blocks
          and bulk["cut"]==bulk["errored"]=="0" and int(spec["slots"])==slots
          and int(charge["slots"])==slots
          and 2048<=slots<=131072 and slots%32==0,"粒子池任务、随机流或统计块不符。")
    groups=blocks//width
    check(len(control)==1 and len(series)==groups,"缺少粒子池提交记录。")
    ctl=control[0]
    check(int(ctl["planned"])==blocks and int(ctl["starts"])==groups
          and int(ctl["seeded_slots"])==slots*groups and ctl["launches"]==ctl["waits"]=="1"
          and ctl["checkpoints_bytes"]=="0","粒子池提交或结束次数有误。")
    steps=launches=0
    for group,s in enumerate(series):
        active=0
        first,last=[],[]
        for i in range(group*width,(group+1)*width):
            r={k:int(v) for k,v in owners[i].items()}
            check((r["block"],r["width"],r["slots"],r["history"])==(i,width,slots,rng)
                  and r["primaries"]==photons//blocks and r["children"]==r["born"]>=0
                  and 1<=r["first"]<=r["last"]<=int(s["iterations"]),
                  "粒子池统计归属、次级粒子数或迭代区间有误。")
            counts=[r[k] for k in ("photons","electrons","positrons")]
            check(min(counts)>=0 and sum(counts)>=r["primaries"]+r["children"]
                  and counts[0]>=r["primaries"],"粒子池物理步数不足。")
            active+=sum(counts)
            first.append(r["first"])
            last.append(r["last"])
        steps+=active
        launches+=int(s["iterations"])
        check(first[0]==1 and first==sorted(first) and max(last)==int(s["iterations"])
              and group==int(s["event"]) and 0<int(s["iterations"])==int(s["scored"])<=10000
              and int(s["generated"])==photons//groups and s["cuts"]==s["failed"]=="0"
              and int(s["active"])==active and int(s["cumulative_steps"])==steps,
              "粒子池活动轨迹与输运记录不一致。")
    check(steps==int(bulk["bulk_steps"])==int(mode["pool_steps"])
          and launches==int(spec["launches"])==int(charge["steps"])
          and sum(int(r["electrons"])+int(r["positrons"]) for r in owners)==int(charge["selected"]),
          "粒子池输运总步数异常。")
    return width


def queue_version(log):
    """Validate both the archived launch contract and the grouped revision."""
    rows=[s for s in log.splitlines() if s.startswith("ct_queue_policy=")]
    check(len(rows)==1,"缺少唯一的 GPU 反应队列记录。")
    wide=rows[0].endswith(" layout=2")
    if wide:
        check([s for s in log.splitlines() if s.startswith("ct_accel=")]==["ct_accel=fast-grouped"],
              "GPU 反应队列版本与输运模式不一致。")
    rare="768x1" if wide else "32x1"
    blocks=",".join("128x128" if i==4 else rare for i in range(8))
    expected="ct_queue_policy=separate blocks="+blocks+(" layout=2" if wide else "")
    check(rows[0]==expected,"GPU 反应队列的调度记录异常。")
    return 2 if wide else 1


def pool_trial(log,width):
    grouped=bool(re.search(r"^ct_accel=fast-grouped$",log,re.M))
    check(grouped or (no_grouped_evidence(log)),
          "分组调度记录与实际计算入口不符。")
    accelerated=bool(re.search(r"^ct_accel=",log,re.M))
    large=bool(re.search(r"^ct_large=",log,re.M))
    if accelerated or large:
        check(accelerated!=large,"一段计算包含两种调度凭据。")
        key="ct_accel" if accelerated else "ct_large"
        name=line_values(log,key+"=")[key]
        fixed=name=="fixed"
        chosen=(st.CT_ACCELERATION if accelerated else st.LARGE_TRIALS).get(name)
        charge=line_values(log,"charge_path=")
        queue_version(log)
        kernels=line_values(log,"ct_flight_test=")
        slots=int(charge["slots"])
        if accelerated:
            check(slots in (98304,131072) and width in (2,3),"CT 加速的并发数或统计块数量异常。")
        else:
            check(slots==(65536 if fixed else 131072) and width==(1 if fixed else 2),
                  "组合实验的并发数或统计块数量异常。")
        check(chosen and kernels["ct_flight_test"]==chosen and int(kernels["bytes"])>0
              and slots==int(line_values(log,"mode=")["slots"])
              and int(charge["charge_path"])==(4 if fixed else 6)
              and ("pool_width=" in log)==(not fixed)
              and (fixed or line_values(log,"pool_width=")["history_rng"]=="1"),
              "CT 调度、随机流或光子路径不匹配。")
        flight=line_values(log,"flight_mode=")
        if chosen=="hybrid":
            hybrid_counts(log,grouped=name=="fast-grouped")
            return name
        check("hybrid_soft=" not in log and flight["flight_mode"]==("woodcock" if chosen=="major" else "standard")
              and ("ct_flight_cache=" in log)==(chosen=="packed")
              and ("same_medium_steps=" in log)==(chosen=="walk") and "walk_error=" not in log,
              "实际飞行模式与 CT 配置不符。")
        steps=int(line_values(log,"gamma_port_steps=")["gamma_port_steps"])
        if chosen=="packed":
            cache=line_values(log,"ct_flight_cache=")
            hits,fills=int(cache["cache_hits"]),int(cache["cache_refreshes"])
            check(cache["ct_flight_cache"]=="1" and hits+fills==steps and min(hits,fills)>0,
                  "查表复用记录不完整。")
        elif chosen=="walk":
            walk=line_values(log,"same_medium_steps=")
            runs=int(walk["runs"])
            check((0 if accelerated else 1)<=runs<=int(walk["same_medium_steps"])<=24*runs
                  and walk["checked"]==walk["interfaces"]=="0","同材料跨格计数异常。")
        else:
            check(0<int(flight["wood_real"])+int(flight["wood_exit"])<=steps
                  and int(flight["wood_null"])>=(0 if accelerated else 1),"Woodcock 记录异常。")
        return name
    mode=line_values(log,"pool_width=")
    charge=line_values(log,"charge_path=")["charge_path"]
    if mode["history_rng"]=="1":
        if width>1 and charge=="6":return "positron"
        if charge=="4":return "pool" if width>1 else "history"
    return "diagnostic"


def check_device(folder,log,spec,photons,blocks):
    gpu_device=re.findall(r"^active_device=(.+)$",log,re.M)
    bulk=line_values(log,"bulk_steps=")
    series=columns(folder/"series.csv")
    width=1
    pooled=re.search(r"^pool_width=",log,re.M) is not None
    check((folder/"pool-blocks.csv").exists()==pooled,"粒子池凭据缺失或模式不符。")
    if pooled:
        width=check_pool(log,series,columns(folder/"series-control.csv"),
                         columns(folder/"pool-blocks.csv"),photons,blocks)
    launches=sum(int(t["iterations"]) for t in series)
    check(len(gpu_device)==1 and int(bulk["generated"])==photons and
          bulk["cut"]==bulk["errored"]=="0" and int(bulk["events"])==len(series)*width==blocks and
          launches==int(spec["launches"])>0 and sum(int(x["generated"]) for x in series)==photons and
          all(int(x["failed"])==int(x["cuts"])==0 and x["iterations"]==x["scored"] for x in series) and
          int(bulk["bulk_steps"])==int(series[-1]["cumulative_steps"])>0,
          "显卡输运不完整或有粒子未完成。")
    check("material_match=1 stock_control=0" in log and line_values(log,"gamma_port_steps=")["invalid"]=="0"
          and line_values(log,"urban_samples=")["invalid"]=="0","设备物理记录异常。")
    pe=line_values(log,"pe_final_source=")
    route=line_values(log,"pe_final_dispatch=")
    xs_error=float(pe["pe_xs_max_relative_error"])
    shell_error=float(pe["pe_shell_max_relative_error"])
    check(pe["pe_final_source"]==route["pe_final_dispatch"]=="epics2017"
          and 0<=xs_error<1.e-10 and 0<=shell_error<1.e-10 and int(pe["pe_elements"])>0
          and int(pe["pe_xs_samples"])>0 and int(pe["pe_shell_samples"])>0,"光电数据或截面核对失败。")
    dispatch=columns(folder/"dispatch.csv")
    queue=[row for row in dispatch if row["action"]=="photoel-livermore"]
    check(len(queue)==1 and queue[0]["id"]==pe["pe_action"] and queue[0]["enabled"]=="1"
          and int(queue[0]["processed"])==int(queue[0]["submitted"])>0,"光电末态未进入指定设备队列。")
    photoelectric=dict(data=pe["pe_final_source"],processed=int(queue[0]["processed"]),
                       elements=int(pe["pe_elements"]),shells=int(pe["pe_shells"]),xs_error=xs_error,
                       shell_error=shell_error,xs_samples=int(pe["pe_xs_samples"]),
                       shell_samples=int(pe["pe_shell_samples"]))
    actions=columns(folder/"gamma-actions.csv")
    interactions=[sum(int(t[k]) for k in ("phot","compt","conv","rayl")) for t in actions]
    check([int(t["medium"]) for t in actions]==list(range(len(actions)))
          and sum(interactions)==int(line_values(log,"gamma_port_steps=")["gamma_port_choices"]),
          "光子过程合计不一致。")
    check(sum(int(q["phot"]) for q in actions)==photoelectric["processed"],
          "各材料光电反应合计与队列处理量不符。")
    charge=columns(folder/"urban-actions.csv")
    check(len(charge)==2*len(actions) and all(int(c["error"])==0 and
          (int(c["medium"]),int(c["positive"]))==divmod(i,2) for i,c in enumerate(charge)),
          "带电粒子诊断记录不完整。")
    extra={}
    if pooled or re.search(r"^ct_(large|accel)=",log,re.M):
        extra["pool_trial"]=pool_trial(log,width)
    if "subcut" in charge[0]:
        for c in charge:
            check(0<=sum(int(c[k]) for k in ("clamped","boundary","subcut"))<=int(c["calls"]),
                  "边界统计次数异常。")
            for k in ("boundary","subcut"):
                count=int(c[k])
                carried=float(c[k+"_carry_MeV"])
                check(count>=0 and math.isfinite(carried) and carried>=0 and (carried>0)==(count>0),
                      "带电粒子边界剩余能量异常。")
        extra["charged_boundary"]=dict(
            calls=sum(int(t["calls"]) for t in charge),
            overshoot=sum(int(t["boundary"]) for t in charge),
            subcut=sum(int(t["subcut"]) for t in charge),
            overshoot_mev=math.fsum(float(t["boundary_carry_MeV"]) for t in charge),
            subcut_mev=math.fsum(float(t["subcut_carry_MeV"]) for t in charge))
    return dict(**extra,device=gpu_device[0],steps=int(bulk["bulk_steps"]),interactions=interactions,
                iterations=launches,geometry_caution="incompatible with the current ORANGE simple safety" in log,
                photoelectric=photoelectric)


def _check_dims(log,tail,case,g):
    """Validate the main log's optional dims/spacing_mm (contract section 2)."""
    line=None
    if "dims" in tail and "spacing_mm" in tail:
        line=tail
    else:
        for candidate in log.splitlines():
            if "dims=" in candidate and "spacing_mm=" in candidate:
                line=dict(p.split("=",1) for p in candidate.split() if "=" in p)
                break
    if line is None:
        if case is not None and generic(g):
            check(False,"输运日志缺少原生网格的 dims/spacing_mm 记录。")
        return
    try:
        dims=[int(v) for v in line["dims"].split(",")]
        spacing=[float(v) for v in line["spacing_mm"].split(",")]
    except (KeyError,ValueError):
        raise ValueError("输运日志的 dims/spacing_mm 格式有误。") from None
    if case is not None:
        check(dims==list(geo.shape(g)) and len(spacing)==3
              and all(math.isclose(a,b,rel_tol=1.e-9,abs_tol=1.e-9)
                      for a,b in zip(spacing,geo.spacing(g))),
              "输运日志的网格尺寸或间距与病例不一致。")


def execution(folder,cfg,arm,case,g,*,geometry_check=None):
    log=(folder/"run.log").read_text(encoding="utf8",errors="replace")
    gpu=arm=="gpu"
    tail=line_values(log,"mode=")
    packet=50 if gpu else 1
    check(tail["mode"]==("pipeline" if gpu else "mt") and int(tail["bins"])==300 and
          int(tail["threads"])==(1 if gpu else cfg["threads"]) and int(tail["side"])==0 and
          int(tail["beam_mm"])==10 and int(tail["roi_mm"])==10 and int(tail["chord"])==1 and
          int(tail["cut_um"])==700 and int(tail["packet"])==packet and
          int(tail["source_seed"])==cfg["seed"] and int(tail["transport_seed"])==st.seed2(cfg["seed"])
          and (folder/"centers.txt").read_bytes()==st.centers_text(cfg["points"]),
          "输运参数和任务记录不一致。")
    groups_file=folder/"point-targets.txt"
    if "point_targets" in cfg:
        check(not groups_file.is_symlink() and groups_file.is_file() and
              groups_file.read_bytes()==st.targets_text(cfg["point_targets"]),"球心靶区归属记录不一致。")
    else:
        check(not groups_file.exists() and not groups_file.is_symlink(),"发现意外的球心归属记录。")
    if "plan" in cfg:
        import layout_model,beam_model
        trace=line_values(log,"planned_apertures=")
        plan=cfg["plan"]
        check((folder/"apertures.txt").read_bytes()==layout_model.source_text(plan)
              and int(trace["planned_apertures"])==len(cfg["points"])
              and int(trace["planned_directions"])==beam_model.directions(plan["beam"])
              and int(trace.get("planned_arcs",0))==(len(beam_model.compiled_arcs(plan["beam"]))
                  if plan["beam"]["mode"]=="sweep" else 0)
              and int(trace["variable_spots"])==int(len(set(beam_model.spot_weights(plan)))>1),
              "源端使用的球径、射束直径或数量与方案不符。")
    _check_dims(log,tail,case,g)
    packets=int(tail["batches"])*packet
    blocks=packets//50
    nph=int(tail["photons"])
    if "plan" in cfg and not gpu:
        check(int(line_values(log,"geant4_checked_primaries=")["geant4_checked_primaries"])==nph,
              "Geant4 实际生成的初级光子未通过逐个核验。")
    check(packets%50==0 and 100<=packets<=cfg["packets"] and
          nph==st.photons_per_packet(cfg["points"])*packets,"入射光子数错误。")
    if cfg["spectrum"]=="mono":
        check(int(tail["input_kev"])==nph*6000 and int(tail["spectrum_bins"])==0,"单能光子数不匹配。")
    else:
        rows=columns(folder/"incident.csv")
        check((folder/"spectrum.csv").read_bytes()==st.incident_spectrum(cfg) and
              len(rows)==int(tail["spectrum_bins"]) and
              sum(int(q["photons"]) for q in rows)==nph and
              sum(int(q["photons"])*int(q["energy_kev"]) for q in rows)==int(tail["input_kev"]),
              "能谱与入射光子记录不符。")
    measured,=columns(folder/"resident.csv")
    check(int(measured["source_engine"])==(2 if gpu else 1)
          and int(measured["primary_count"])==nph and int(measured["packet_count"])==packets
          and measured["source_hash"]==tail["source_hash"] and int(tail["source_hash"])>0
          and int(measured["primary_payload_h2d"])==0,"入射光子记录不匹配。")
    if gpu:
        check(int(measured["device_batches"])==int(measured["graph_batches"])==blocks and
              int(measured["graph_nodes"])>0 and int(measured["staged_batches"])==0 and
              int(measured["graph_iterations"])==int(tail["launches"]),"未执行完整的设备循环。")
        detail=check_device(folder,log,tail,nph,blocks)
        if "pool_trial" in detail:
            check((cfg.get("case_id")=="ctsynthetic" or detail["pool_trial"] in st.CT_ACCELERATION)
                  and cfg["phantom"]=="case" and "scoring_grid" in cfg
                  and cfg["engine"]=="gpu" and not cfg["adaptive"]
                  and st.flight(cfg)==st.session_flight(detail["pool_trial"])
                  and detail["pool_trial"]!="diagnostic",
                  "此粒子池模式不能写入累计任务。")
        detail["flight"]=photon_flight(cfg,log)
    else:detail=dict(device=f'Geant4 · {cfg["threads"]} 线程',steps=None,interactions=None,iterations=None)
    tables=audit_materials(folder,log,cfg,arm,case,g,geometry_check)
    if gpu:
        check(len(detail["interactions"])==len(tables["g4"]),"材料分支不全。")
        if case is not None:detail["ct_navigation"]=line_values(log,"ct_navigator=")["ct_navigator"]
    if cfg["adaptive"]:
        end=line_values(log,"precision_bp=")
        check(int(end["precision_bp"])==st.REGION_BP and int(end["actual_packets"])==packets and
              end["achieved"] in ("0","1") and (end["achieved"]=="1" or packets==cfg["packets"]),
              "停止条件异常。")
        met=end["achieved"]=="1"
    else:
        check(packets==cfg["packets"] and "achieved=" not in log,"固定包数未完成。")
        met=None
    return dict(**detail,packets=packets,blocks=blocks,photons=nph,source_hash=tail["source_hash"],
                input_kev=int(tail["input_kev"]),hits=int(tail["hits"]),total_mev=float(tail["MeV"]),
                cut_and_materials=tables,met=met)


def batch_rse(v):
    if len(v)<=1 or not np.any(v):return None
    return np.std(v,axis=0,ddof=1)/math.sqrt(len(v))/np.mean(v,axis=0)


def verify_scores(folder,info,cfg,samples,energies,*,rounded=False):
    groups=len(cfg["points"])*3
    n=info["blocks"]
    rows=columns(folder/"site-blocks.csv")
    edges=columns(folder/"midpoint-blocks.csv")
    e=len(samples)-groups
    check(len(rows)==n*groups and e>=0 and len(edges)==n*e,"缺少局部读数。")
    accumulation=np.zeros((n,len(samples)))
    observed=np.zeros_like(accumulation)
    for t in range(n):
        for j,(meta,_) in enumerate(samples):
            if j<groups:
                row=rows[t*groups+j]
                check(int(row["site"])==j+1 and int(row["region"])==meta["kind"]+1,"球壳编号不一致。")
            else:
                row=edges[t*e+j-groups]
                check(int(row["edge"])==j-groups+1 and int(row["point_a"])==meta["a"] and
                      int(row["point_b"])==meta["b"] and int(row["mutual"])==int(meta["mutual"]),
                      "近邻中点编号不一致。")
            check(int(row["block"])==t+1 and int(row["voxels"])==meta["voxels"],
                  "局部体积和输运记录不一致。")
            accumulation[t,j]=float(row["cumulative_MeV"])
            observed[t,j]=float(row["rse"])
    close(accumulation[-1],energies,"三维网格局部积分与逐批读数不一致。",rtol=8.e-8 if rounded else 3.e-9)
    batch=np.diff(accumulation,axis=0,prepend=0.)
    check((batch>=-1.e-9).all(),"累计剂量意外下降。")
    old=columns(folder/"batches.csv")
    step=len(old)//n
    check(len(old)==n*step and step in (1,50) and sum(int(q["hits"]) for q in old)==info["hits"],
          "计分命中记录不一致。")
    full=np.array([[float(r[q]) for q in ("other","target","within","between")] for r in old])
    close(full.sum(),info["total_mev"],"分区与网格能量不守恒。")
    gross=full[:,1:].reshape(n,step,3).sum(axis=1)
    close(batch[:,:groups].reshape(n,3,groups//3).sum(axis=2),gross,"逐批与分区累计量不匹配。")
    for t in range(n):
        sub=batch[:t+1]
        mean=sub.mean(axis=0)
        err=np.full_like(mean,-1.)
        active=mean>0
        if t:err[active]=batch_rse(sub[:,active])
        close(err,observed[t],"局部统计误差核对失败。",rtol=2.e-7,atol=1.e-9)
    if cfg["adaptive"]:
        records=columns(folder/"precision.csv")
        control=0
        check([int(r["blocks"]) for r in records]==list(range(12,n+1,2)),"统计检查点缺失。")
        for row in records:
            t=int(row["blocks"])
            se=batch_rse(gross[:t])
            close(se,[float(row[x]) for x in ("target","within","between")],"分区统计误差不一致。")
            passes=np.all(se<=st.REGION_BP/10000) and np.all((observed[t-1]>=0)&(observed[t-1]<=st.LOCAL_BP/10000))
            control=control+1 if passes else 0
            check(control==int(row["streak"]) and (control<2 or t==n),"停止位置不匹配。")
        check((control==2)==info["met"],"停止状态不同。")
    return observed[-1],batch_rse(gross),accumulation[-1],batch


def check_ct_graph(folder,arm,cfg,case,info,g):
    """Check actual input mask, block count, kernel path and bytes transferred."""
    check(sha(folder/"ct-target.bits")==sha(case/"gtv.bits"),"输运靶区与病例不同。")
    log=(folder/"run.log").read_text(encoding="utf8",errors="replace")
    trace=line_values(log,"gtv_engine=")
    audit=read(case/"audit.json")
    # New audit schema records the exact integer count.  Historical schema 1
    # audits only have the 1 mm volume, where the count equals mL*1000.
    if "overlay_voxels" in audit:
        voxels=int(audit["overlay_voxels"])
    else:
        voxels=int(round(audit["overlay_ml"]*1000))
    n=info["blocks"]
    check(int(trace["gtv_engine"])==(2 if arm=="gpu" else 1)
          and int(trace["gtv_blocks"])==n and int(trace["gtv_cells"])==voxels
          and int(trace["gtv_record_bytes"])==32*n,"肿瘤逐批统计来源异常。")
    if arm=="cpu":
        check("ct_dose_engine=" not in log,"CPU 结果带有显卡计算标记。")
        return None
    fields=line_values(log,"ct_dose_engine=")
    model=audit.get("calibration")
    rho=[r["density"] for r in model["table"]] if model else list(RHO)
    cells=geo.count(g) if generic(g) else SIZE**3
    if "dose_spacing_mm" in fields or "material_spacing_mm" in fields:
        spacing={name+"_spacing_mm":g[name]["spacing_mm"] for name in ("dose","material")}
        check(generic(g) and all(key in fields for key in spacing), "显卡网格间距记录不完整。")
        mode={key:[float(v) for v in fields.pop(key).split(",")] for key in spacing}
    else:
        # Pre-fix native logs used 1 as the material/dose ratio, even on anisotropic CT.
        spacing=dict(dose_pitch_mm=1,material_pitch_mm=1 if generic(g) else g["legacy_pitch_mm"])
        mode={}
    mode.update({k:int(v) for k,v in fields.items()})
    check(mode==dict(ct_dose_engine=2,dose_cells=cells,**spacing,dose_primaries=info["photons"],
          dose_map_d2h=cells*4,energy_map_d2h=cells*8 if cfg["save_grid"] else 0,
          gtv_trace_d2h=cfg["packets"]//50*32,material_totals_d2h=len(rho)*8),
          "显卡剂量核或数据传输记录异常。")
    rows=columns(folder/"ct-dose.csv")
    check([int(q["material"]) for q in rows]==list(range(len(rho))) and
          [float(q["density_g_cm3"]) for q in rows]==rho,"显卡剂量材料或密度不同。")
    info["device_dose"]=mode
    return np.asarray([float(q["energy_MeV"]) for q in rows],dtype="f8")


def gtv_readings(folder,info,voxels,integral,rounded):
    rows=columns(folder/"gtv-blocks.csv")
    n=info["blocks"]
    check(len(rows)==n and [int(t["block"]) for t in rows]==list(range(1,n+1)) and
          all(int(t["voxels"])==voxels for t in rows),"靶区每批的体素数或编号异常。")
    prefix=np.array([float(t["cumulative_MeV"]) for t in rows])
    batch=np.diff(prefix,prepend=0.)
    check(np.isfinite(batch).all() and (batch>=0).all(),"肿瘤累计能量无效。")
    close(prefix[-1],integral,"靶区逐批与三维剂量不匹配。",rtol=8.e-8 if rounded else 3.e-9)
    for t in range(n):
        se=batch_rse(batch[:t+1])
        close(-1. if se is None else se,float(rows[t]["rse"]),"肿瘤逐批标准误不一致。",rtol=1.e-7,atol=1.e-10)
    return float(prefix[-1]),batch.tolist(),float(se) if se is not None else None


def energy_from_dose(dose,grid,region,samples,fac,g,density=None):
    """Independently integrate the compact on-device map. Do not create a
    substitute energy file or label the rounded integrals as raw tallies."""
    volume=geo.voxel_volume(g)
    shape=geo.shape(g)
    if density is None:density=Density(grid)
    components=np.zeros(len(density.rho))
    for i in range(0,shape[0],12):
        mat=density.ids[i:i+12]
        section=dose[i:i+12]
        check(np.isfinite(section).all() and section.min()>=0,"剂量网格含无效数。")
        components+=np.bincount(mat.ravel(),weights=(section*density.rho[mat]*volume/fac).ravel(),minlength=len(density.rho))
    def score(subset):
        return float(np.sum(dose[subset]*density[subset]*volume)/fac)
    return components,(score(region) if region is not None else None),np.array([score(ids) for _,ids in samples])


def lookup(folder,cfg,arm,case,grid,region,samples,g,output=None,density=None):
    if density is None:density=Density(grid,case)
    info=execution(folder,cfg,arm,case,g)
    path=folder/"energy.f64"
    fac=DOSE_FACTOR/info["photons"]
    dest=(output or folder.parent)/(arm+".f32")
    gpu_map=(case is not None and arm=="gpu")
    compact=gpu_map and not cfg["save_grid"]
    shape=geo.shape(g)
    volume=geo.voxel_volume(g)
    if case is not None:
        check_ct_geometry(folder,g,case,required=generic(g))
    totals=check_ct_graph(folder,arm,cfg,case,info,g) if case is not None else None
    if gpu_map:
        check(not dest.is_symlink() and dest.is_file() and dest.stat().st_size==geo.dose_bytes(g),
              "未找到显卡输出的完整剂量地图。")
    if compact:
        check(not path.exists(),"精简模式不应包含原始能量文件。")
        dose=np.memmap(dest,dtype="<f4",shape=shape,mode="r")
        components,integral,energy=energy_from_dose(dose,grid,region,samples,fac,g,density)
        info["energy_sha256"]=None
    else:
        check(not path.is_symlink() and path.stat().st_size==geo.energy_bytes(g),"三维能量网格大小不正确。")
        x=np.memmap(path,dtype="<f8",shape=shape,mode="r")
        check(0<=x.min()<=x.max()<info["input_kev"]*.001,"网格含无效沉积。")
        close(x.sum(),info["total_mev"],"总沉积能量不同。")
        components=np.bincount(density.ids.ravel(),weights=x.ravel(),minlength=len(density.rho))
        integral=float(x[region].sum()) if region is not None else None
        energy=np.array([x[ids].sum() for _,ids in samples])
        info["energy_sha256"]=sha(path)
    if totals is not None:
        close(totals,components,"显卡材料积分与网格不一致。",rtol=8.e-8 if compact else 3.e-9)
        components=totals
    close(components.sum(),info["total_mev"],"材料间能量合计不符。")
    if density.model:info["medium_mev"]=components.tolist()
    info["material_mev"]=density.by_tissue(components).tolist()
    if region is not None:
        count=int(np.count_nonzero(region))
        grams=float(density[region].sum())*volume*.001
        a,blocks,rse=gtv_readings(folder,info,count,integral,compact)
        info["gtv"]=dict(grams=grams,voxels=count,mev=a,mean=fac*a*.001/grams,rse=rse,blocks_mev=blocks)
    else:info["gtv"]=None
    errors,gross,cumulative,blocks=verify_scores(folder,info,cfg,samples,energy,rounded=compact)
    info["regional_rse"]=gross.tolist()
    site=[]
    # Keep the double precision block scores even in compact mode. The map
    # is an independent check and is never used to infer a missing batch.
    for (meta,ids),value,se in zip(samples,cumulative,errors):
        site.append(dict(dose=float(fac*value*.001/meta["grams"]),rse=float(se) if se>=0 else None,mev=float(value)))
    info["signals"]=site
    info["_blocks"]=blocks
    if output is not None or gpu_map:
        if not gpu_map and not dest.exists():
            with dest.open("xb") as stream:
                for i in range(0,shape[0],15):
                    m=density[i:i+15]
                    (x[i:i+15]*fac/(m*volume)).astype("<f4").tofile(stream)
        check(dest.is_file() and not dest.is_symlink() and dest.stat().st_size==geo.dose_bytes(g),
              "剂量网格写入不完整。")
        dose=np.memmap(dest,dtype="<f4",shape=shape,mode="r")
        if not compact:
            for i in range(0,shape[0],15):
                origin=x[i:i+15]*fac/(density[i:i+15]*volume)
                check(np.array_equal(origin.astype("<f4"),dose[i:i+15]),"逐体素剂量换算与文件不同。")
        for result,(_,ids) in zip(site,samples):
            close(result["dose"],np.average(dose[ids],weights=density[ids]*volume),
                  "局部质量加权剂量核对失败。",rtol=8.e-8)
        info["dose_sha256"]=sha(dest)
    return info


def compare(a,b):
    if a<=0:return None
    return 100*(b/a-1)


def precision_review(records,devices):
    """Research targets apply to every site, separate from adaptive stopping."""
    review=[]
    for k,goal in enumerate(st.REVIEW_RSE):
        group=[r for r in records if r["kind"]==k]
        status=dict(label=KINDS[k],goal=goal,count=len(group))
        for arm in devices:
            values=[r[arm]["rse"] for r in group]
            valid=[x for x in values if x is not None and math.isfinite(x) and x>=0.]
            status[arm]=dict(passed=sum(1 for x in valid if x<=goal),
                             missing=len(values)-len(valid),worst=max(valid,default=None))
        review.append(status)
    return review


def combine(cfg,case,labels,region,samples,devices,common_packets):
    pair="cpu" in devices and "gpu" in devices
    matched=None
    gtv_diff=None
    if pair:
        a,b=devices["cpu"],devices["gpu"]
        matched=a["packets"]==b["packets"]
        if matched:
            for k in ("source_hash","input_kev","photons"):
                check(a[k]==b[k],"两端的光子样本不一致。")
        else:check(cfg["adaptive"],"两端没有使用同一批光子。")
        if case:gtv_diff=compare(a["gtv"]["mean"],b["gtv"]["mean"])
    summaries=[]
    records=[]
    for idx,(item,_) in enumerate(samples):
        row={**item}
        for arm in devices:row[arm]=devices[arm]["signals"][idx]
        row["difference"]=compare(row["cpu"]["dose"],row["gpu"]["dose"]) if pair else None
        records.append(row)
    for k in range(4):
        subset=[r for r in records if r["kind"]==k]
        result=dict(label=KINDS[k],n=len(subset))
        for arm in devices:
            mass=sum(row["grams"] for row in subset)
            result[arm]=sum(row[arm]["dose"]*row["grams"] for row in subset)/mass if mass else None
            valid=[row[arm]["rse"] for row in subset if row[arm]["rse"] is not None]
            result[arm+"_rse"]=max(valid) if valid and len(valid)==len(subset) else None
        if pair:
            result["difference"]=compare(result["cpu"],result["gpu"]) if subset else None
            gaps=[abs(r["difference"]) for r in subset if r["difference"] is not None]
            result["extreme"]=max(gaps) if gaps else None
        summaries.append(result)
    casespec=None
    if case is not None:
        casespec=read(case/"audit.json")
        casespec["display_z_mm"]=read(case/"case.json")["z_mm"]
        casespec["case_digest"]=sha(case/"case.json")
    block_energy={a:t.pop("_blocks") for a,t in devices.items()}
    stats,contrasts=paired.summarize(devices,records,block_energy,common_packets)
    if casespec and casespec.get("structures"):
        stats["targets"]=structures.target_statistics(casespec["structures"],devices,records,
                                                      block_energy,common_packets)
    check(stats["paired"]==bool(matched),"入射光子配对确认失败。")
    for item,delta in zip(records,contrasts):
        item["contrast"]=delta
        if item["difference"] is not None:
            close(item["difference"],delta["pct"],"局部逐批相对差核验失败。")
    for engine in devices.values():del engine["signals"]
    rho=list(RHO)
    if casespec and casespec.get("calibration"):
        # For the five composition rows, report the volume-weighted
        # density of occupied bins. No value is defined for an empty row.
        table=casespec["calibration"]["table"]
        for i in range(5):
            rows=[r for r in table if r["tissue"]==i and r["voxels"]]
            rho[i]=(math.fsum(r["density"]*r["voxels"] for r in rows) /
                    sum(r["voxels"] for r in rows)) if rows else None
    return dict(version=st.VERSION,config=cfg,case=casespec,matched=matched,devices=devices,
                labels=list(LABELS),materials=list(NAMES),density_g_cm3=rho,
                material_voxels=np.bincount(labels.ravel(),minlength=5).tolist(),
                precision_review=precision_review(records,devices),
                change_pct=gtv_diff,summaries=summaries,locations=records,scale=DOSE_FACTOR,statistics=stats)


def tabulate(result):
    rows=[]
    for pos in result["locations"]:
        row=dict(位置=pos["label"],类别=KINDS[pos["kind"]],球心编号=pos["a"],近邻编号=pos["b"],
                 X_mm=pos["center"][0],Y_mm=pos["center"][1],Z_mm=pos["center"][2],
                 体素数=pos["voxels"],质量_g=pos["grams"],靶内体积分数=pos["in_gtv"])
        for arm in result["devices"]:
            row[arm+"_uGy_per_M"]=pos[arm]["dose"]
            row[arm+"_MeV"]=pos[arm]["mev"]
            row[arm+"_rse"]=pos[arm]["rse"]
        row["GPU相对CPU变化百分数"]=pos["difference"]
        delta=pos.get("contrast") or {}
        row["GPU减CPU_uGy_per_M"]=delta.get("delta")
        row["剂量差标准误_uGy_per_M"]=delta.get("se")
        row["相对差标准误_百分点"]=delta.get("pct_se")
        rows.append(row)
    return rows


def analyze_structures(result,root,case,grid,g,density=None):
    group=(result.get("case") or {}).get("structures")
    if group:
        if density is None:density=Density(grid,case)
        result["structures"]=structures.analyze(root,case,group,g,density[:],result["devices"],
                                                result.get("independent_grid"))


def evaluate(root,cases,cfg,output=True):
    cfg=st.validated(cfg,cases)
    case=checked_case(cases,cfg)
    grid,region,g=geometry(cfg,case)
    density=Density(grid,case)
    samples=slots(cfg["points"],grid,region,g,cfg.get("point_targets"),density)
    devices={}
    for arm in st.modes(cfg):
        devices[arm]=lookup(root/arm,cfg,arm,case,grid,region,samples,g,root if output else None,density)
    if len(devices)==2 and devices["cpu"]["packets"]==devices["gpu"]["packets"] and cfg["spectrum"]!="mono":
        check(sha(root/"cpu"/"incident.csv")==sha(root/"gpu"/"incident.csv"),"入射能谱明细存在差异。")
    common=paired.verify_sources(root,devices)
    result=combine(cfg,case,grid,region,samples,devices,common)
    if "dose_grid" in cfg:
        import dosegrid
        result["independent_grid"]=dosegrid.evaluate(root,cfg["dose_grid"],g,density[:],region,
                                                     devices,write=bool(output))
    analyze_structures(result,root,case,grid,g,density)
    if output:
        save_csv(root/"positions.csv",tabulate(result))
        write(root/"measurement.json",result)
    return result


def validate_result(root,cases):
    saved=read(root/"measurement.json")
    if "scoring" in saved["config"]:
        import study_job
        return study_job.validate_result(root,cases)
    if "long_run" in saved or st.is_long(saved["config"]):
        import longmeasure
        return longmeasure.validate_result(root,cases)
    cfg=st.validated(saved["config"],cases)
    case=checked_case(cases,cfg)
    if case:check(saved["case"]["case_digest"]==sha(case/"case.json"),"病例版本已改变。")
    grid,region,g=geometry(cfg,case)
    density=Density(grid,case)
    samples=slots(cfg["points"],grid,region,g,cfg.get("point_targets"),density)
    shape=geo.shape(g)
    volume=geo.voxel_volume(g)
    check(len(samples)==len(saved["locations"]) and set(saved["devices"])==set(st.modes(cfg)),
          "模拟结果缺少读数。")
    # 0.12 predates the Woodcock/device-loop log lines; it is verified like
    # 0.11 from the stored arrays and its own receipt instead of re-reading
    # today's log contract.  0.14 and the current version are fully rebuilt.
    current=saved["version"] in (st.VERSION,"0.14.0-woodcock")
    if not current:
        check(saved["version"] in ("0.11.0-ct","0.12.0-ct"),"不支持的结果版本。")
    else:
        check(read(root/"version.json")["version"]==saved["version"] and
              cfg==st.validated(read(root/"request.json"),cases),"输入版本或参数发生变化。")
    rebuilt={}
    for arm,entry in saved["devices"].items():
        p=root/(arm+".f32")
        if case:
            check_ct_geometry(root/arm,g,case,required=current and generic(g))
        check(p.stat().st_size==geo.dose_bytes(g) and sha(p)==entry["dose_sha256"],"剂量数据发生变化。")
        dose=np.memmap(p,dtype="<f4",shape=shape,mode="r")
        check(np.isfinite(dose).all() and np.min(dose)>=0,"剂量网格无效。")
        area=0.
        for j in range(0,shape[0],12):
            area+=np.sum(dose[j:j+12]*density[j:j+12]*volume)
        close(area*entry["photons"]/DOSE_FACTOR,entry["total_mev"],"剂量未能还原总沉积能量。",rtol=1.e-7)
        if region is not None:
            close(np.average(dose[region],weights=density[region]*volume),entry["gtv"]["mean"],
                  "靶区剂量不能复算。",rtol=1.e-7)
        for row,(meta,indices) in zip(saved["locations"],samples):
            check(all(row[k]==v for k,v in meta.items()),"位置定义不一致。")
            close(np.average(dose[indices],weights=density[indices]*volume),row[arm]["dose"],
                  "取样位置剂量无法复算。",rtol=1.e-7)
        if (root/arm/"energy.f64").is_file():
            check(sha(root/arm/"energy.f64")==entry["energy_sha256"],"原始三维能量发生改变。")
        if case:
            source=calibration.MEDIUM_FILE if density.model else "ct-material.u8"
            check(sha(root/arm/"ct-material.u8")==sha(case/source),"材料分区变更。")
        if current:
            # Build observations from the files, even when the raw map was
            # intentionally omitted. Never infer an RSE from a final image.
            info=execution(root/arm,cfg,arm,case,g)
            totals=check_ct_graph(root/arm,arm,cfg,case,info,g) if case else None
            check(all(entry[k]==v for k,v in info.items()),"输运、物理或设备记录变化。")
            m=np.asarray(entry["material_mev"])
            components,integral,energies=energy_from_dose(dose,grid,region,samples,DOSE_FACTOR/info["photons"],g,density)
            if density.model:
                close(components,entry["medium_mev"],"分密度能量变化。",rtol=1.e-7)
            if totals is not None:
                close(totals,components,"GPU 密度分档能量变化。",rtol=1.e-7)
            close(density.by_tissue(components),m,"分材料积分发生变化。",rtol=1.e-7)
            if region is not None:
                count=int(np.count_nonzero(region))
                mass=float(density[region].sum())*volume*.001
                total,series,rse=gtv_readings(root/arm,info,count,integral,True)
                info["gtv"]=dict(grams=mass,voxels=count,mev=total,
                    mean=DOSE_FACTOR/info["photons"]*total*.001/mass,rse=rse,blocks_mev=series)
            else:info["gtv"]=None
            check(info["gtv"]==entry["gtv"],"肿瘤剂量或逐批标准误变更。")
            errors,gross,cumulative,blocks=verify_scores(root/arm,info,cfg,samples,energies,rounded=True)
            close(gross,entry["regional_rse"],"分区统计误差变更。")
            info["_blocks"]=blocks
            info["signals"]=[dict(dose=float(DOSE_FACTOR/info["photons"]*value*.001/meta["grams"]),
                    rse=float(se) if se>=0 else None,mev=float(value))
                    for (meta,_),value,se in zip(samples,cumulative,errors)]
            rebuilt[arm]=info
            if cfg["save_grid"]:check((root/arm/"energy.f64").is_file(),"缺少原始三维能量。")
    if current:
        common=paired.verify_sources(root,rebuilt)
        contrast=combine(cfg,case,grid,region,samples,rebuilt,common)
        contrast["version"]=saved["version"]
        if "dose_grid" in cfg:
            import dosegrid
            contrast["independent_grid"]=dosegrid.evaluate(root,cfg["dose_grid"],g,density[:],region,
                                                          rebuilt,write=False)
        analyze_structures(contrast,root,case,grid,g,density)
        check(all(v==saved[k] for k,v in contrast.items() if k!="devices"),
              "逐批统计、配对读数或局部剂量与保存记录不一致。")
    return saved
