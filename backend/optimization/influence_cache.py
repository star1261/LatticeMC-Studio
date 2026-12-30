"""Read-only, seed-addressed sparse influences from the ordinary GPU histories.

A completed segment has sorted unique (angle, spot, voxel) keys, its original
ordinary scores on the requested support and the transport proofs. A temporary
stage is never treated as accepted, even if the program was interrupted.
"""
from __future__ import annotations

from contextlib import contextmanager
from hashlib import sha256
import math
from pathlib import Path
import os
import re
import shutil
import tempfile
import time

import numpy as np

import calibration
import influence_input
import influence_regions
import measure
import records
import settings as st
import study_job
from settings import check

FORMAT="component-segment-3"
FILES=("keys.u32","energy.f64","reference.f64","roundoff.f64","proof.zip")
CACHE="influence"


def directory(space,*,create=False):
    root=space.case.parent.parent
    for name in (CACHE,space.key):
        p=root/name
        if create:p.mkdir(exist_ok=True)
        check(not p.is_symlink() and p.resolve()==p and (not p.exists() or p.is_dir()),
              "剂量分量缓存目录无效。")
        root=p
    return root


def seeds(first,count):
    check(type(first) is int and 1<=first<=10**9 and type(count) is int and 1<=count<=100,
          "分量采集的种子或统计段数无效。")
    return [1+(first-1+i*st.SEGMENT_STRIDE)%10**9 for i in range(count)]


def block_sum(a,b):
    # The two raw blocks were accumulated independently. Save their exact
    # addition residual rather than changing either block or any component.
    total=a+b
    z=total-a
    return total,(a-(total-z))+(b-z)


def closure(keys,energy,reference,audit):
    """Check the actual addition history, never apportion a discrepancy to a beam."""
    from itertools import chain
    n=len(reference)
    check(audit.shape==(3,n) and np.isfinite(audit).all(),"分量舍入记录不完整。")
    rounding,merge,hits=audit
    index=keys%n
    counts=np.bincount(index,minlength=n)
    check(np.all((hits>=counts)&(hits<=0xffffffff)&(hits==np.floor(hits))) and
          np.array_equal(hits==0,reference==0),"分量沉积次数与非零位置不符。")
    # Each addition of non-negative values is bounded by the spacing
    # at the final sum. Include both paths, possible binade crossings
    # and the last addition of the two host blocks.
    ulp=np.spacing(reference)
    bound=(2*hits+1)*ulp
    check(np.isfinite(bound).all() and np.all(np.abs(rounding)<=bound) and
          np.all(np.abs(merge)<=ulp*.5) and
          not np.any(rounding[hits==0]),"实测舍入量超过双精度累加范围。")
    # fsum evaluates the signed closure as one expansion. Computing the
    # two large totals first would introduce a new, unobserved subtraction.
    limit=np.minimum(1.e-12,np.maximum(1.e-25,8*np.finfo(float).eps*(2*hits+3)*bound))
    order=np.argsort(index,kind="stable")
    ordered=energy[order]
    stops=np.cumsum(counts,dtype=np.int64)
    worst=0.
    for col in np.flatnonzero(counts):
        end=stops[col]
        err=abs(math.fsum(chain(ordered[end-counts[col]:end],
                         (-reference[col],-merge[col],-rounding[col]))))
        check(err<=limit[col],"分量沉积与全网格存在未能由舍入解释的能量差，未保存该段。")
        worst=max(worst,err)
    return worst


def recompose(keys,energy,reference,space,audit=None):
    # The reference is the actual ordinary grid in the same launch. Reject a
    # missing positive voxel even if the energy is close to machine precision.
    n=len(space.index)
    check(0<len(keys)==len(energy)<=min(space.capacity["slots"],space.capacity["keys"]) and
          int(keys[-1])<space.capacity["keys"] and np.all(keys[1:]>keys[:-1]) and
          np.isfinite(energy).all() and energy.min()>0. and reference.shape==(n,) and
          np.isfinite(reference).all() and reference.min()>=0.,"分量记录有重复、越界或无效值。")
    sums=np.bincount(keys%n,weights=energy,minlength=n)
    diff=np.abs(sums-reference)
    check(np.array_equal(sums==0,reference==0) and
          np.all(diff<=1.e-14+2.e-12*np.abs(reference)) and
          np.array_equal(sums.astype("<f4"),reference.astype("<f4")),
          "分量重组与同程全网格计分不符，未保存该段。")
    raw=float(diff.max())
    if audit is None:
        check(raw<=1.e-12,"缺少独立舍入证明，分量绝对差超限。")
        return raw
    return raw,closure(keys,energy,reference,audit)


def segment(space,seed,*,optional=False):
    seeds(seed,1)
    p=directory(space)/str(seed)
    if optional and not os.path.lexists(p):return None
    check(p.is_dir() and not p.is_symlink() and p.resolve()==p,"无法读取已核验的分量记录。")
    data=records.regular(p/"receipt.json")
    check(data.stat().st_size<1<<20,"剂量分量记录过大。")
    raw=data.read_bytes()
    check(sha256(raw).hexdigest().encode()==records.regular(p/"receipt.sha256").read_bytes(),
          "剂量分量凭证已改变。")
    entry=st.read(data)
    check(type(entry) is dict and entry.get("schema")==FORMAT and entry.get("seed")==seed and
          entry.get("source")==space.key and entry.get("photons")==space.segment_photons and
          entry.get("per_component")==space.segment_photons//(24*space.spots) and
          re.fullmatch("[0-9a-f]{64}",str(entry.get("engine"))) and
          type(entry.get("entries")) is int and
          0<entry["entries"]<=min(space.capacity["slots"],space.capacity["keys"]) and
          type(entry.get("files")) is dict and set(entry["files"])==set(FILES),
          "分量记录与本次光源、统计范围或历史数不符。")
    for name in FILES:
        check(st.sha(records.regular(p/name))==entry["files"][name],"分量文件已改变，不能复用。")
    k=study_job.array(p/FILES[0],(entry["entries"],),"<u4")
    val=study_job.array(p/FILES[1],k.shape)
    ref=study_job.array(p/FILES[2],(len(space.index),))
    audit=study_job.array(p/FILES[3],(3,len(space.index)))
    check(recompose(k,val,ref,space,audit)==(entry.get("delta_MeV"),entry.get("closure_MeV")),
          "剂量分量复核结果有变化。")
    return entry


def _ordinary(space,path,part):
    folder=path/"gpu"
    ctx=space.ctx
    info=measure.execution(folder,part,"gpu",ctx.case,ctx.g,geometry_check=ctx.geometry_check)
    check(info.get("pool_trial")=="fast-grouped" and info["photons"]==space.segment_photons
          and info["blocks"]==2,"采集分量的入射光子或输运模式异常。")
    counts=study_job.read_samples(records.regular(folder/study_job.SAMPLES).read_bytes(),
                                  part["plan"]["beam"],info["photons"])
    check(len(counts)==24 and min(counts)==max(counts),"分量采集要求等通量的 24 个方向。")
    total,trace,_=study_job.audit(ctx,part,"gpu",folder,info)
    grid=records.regular(folder/"scored-blocks.f64")
    a=study_job.array(grid,(2,ctx.n+1))
    check(np.isfinite(a).all() and a.min()>=0. and not a[:,-1].any() and
          np.allclose(a.sum(1),total,rtol=5.e-12,atol=1.e-8) and
          study_job.close(math.fsum(total),trace["scored_MeV"]) and float(trace["unscored_MeV"])==0.,
          "同程普通网格的能量核对未通过。")
    ref,merge=block_sum(a[0,space.index],a[1,space.index])
    return ref,st.sha(grid),info["source_hash"],merge


def engine_id(folder):
    # Include the actual loaded physics, transport and CT libraries, not their
    # installation paths. The ordered list can contain two different manifests
    # both called fingerprint.json.
    lines=records.regular(folder/"proof.txt").read_text(encoding="utf8").splitlines()
    check(len(lines)>=6 and all(re.fullmatch(r"[0-9a-f]{64}  .+",x) for x in lines),
          "分量计算程序的运行库证明不完整。")
    return sha256(st.canonical([x[:64] for x in lines])).hexdigest()


def publish(space,path,part,*,expected_engine=None):
    """Validate first, commit once. No existing result or patient file is rewritten."""
    seed=part["seed"]
    check(st.read(records.regular(path/"request.json"))==part,"分量任务的执行参数已改变。")
    folder=path/"gpu"
    reference,grid,source,merge=_ordinary(space,path,part)
    engine=engine_id(folder)
    check(expected_engine is None or engine==expected_engine,
          "运行库版本不同，已停止收集，已有分量仍然保留。")
    log=records.regular(folder/"run.log").read_text(encoding="utf8",errors="replace")
    stats=measure.line_values(log,"component_columns=")
    size=int(stats["component_entries"])
    photons=space.segment_photons//(24*space.spots)
    check(int(stats["component_columns"])==len(space.index) and
          int(stats["component_slots"])==space.capacity["slots"] and
          int(stats["component_photons"])==photons and
          0<size<=min(space.capacity["keys"],space.capacity["slots"]),"分量文件的索引、通量或记录数不符。")
    keys=study_job.array(folder/"components.u32",(size,),"<u4")
    values=study_job.array(folder/"components.f64",(size,))
    order=np.argsort(keys,kind="stable")
    keys,values=keys[order],values[order]
    shape=(len(space.index),)
    audit=np.stack((study_job.array(folder/"rounding.f64",shape),merge,
                    study_job.array(folder/"deposits.u32",shape,"<u4")))
    delta,unexplained=recompose(keys,values,reference,space,audit)
    root=directory(space,create=True)
    dest=root/str(seed)
    check(not os.path.lexists(dest),"此段分量已存在，不能追加同一随机历史。")
    with tempfile.TemporaryDirectory(dir=root,prefix=".write-") as temp:
        out=Path(temp)/"segment"
        out.mkdir()
        study_job.output(out/FILES[0],keys,dtype="<u4")
        study_job.output(out/FILES[1],values)
        study_job.output(out/FILES[2],reference)
        study_job.output(out/FILES[3],audit)
        study_job.save_proof(folder,out/FILES[4])
        files={name:st.sha(out/name) for name in FILES}
        record=dict(schema=FORMAT,seed=seed,source=space.key,plan=part["plan_sha256"],engine=engine,
                    photons=space.segment_photons,per_component=photons,entries=size,delta_MeV=delta,closure_MeV=unexplained,
                    source_hash=source,ordinary=grid,files=files)
        st.write(out/"receipt.json",record)
        st.write(out/"receipt.sha256",st.sha(out/"receipt.json").encode())
        out.rename(dest)
    return record


def _prepare(root,space,group):
    cfg=influence_regions.configuration(space.plan,group[0],len(group))
    check(st.validated(cfg,space.case.parent)==cfg and group==seeds(group[0],len(group)),
          "分量采集的历史不连续或快照发生变化。")
    owner=root/"results"/records.identifier()
    owner.mkdir(parents=True)
    case=root/"cases"/space.case.name
    case.mkdir(parents=True)
    # Only files used by the transport reader enter the scratch tree.
    names=["case.json","ct-material.u8","gtv.bits"]
    if "calibration" in space.ctx.meta:names.extend(calibration.FILES)
    for name in names:shutil.copyfile(records.regular(space.case/name),case/name)
    check(st.sha(case/"case.json")==space.source["case"],"开始计算前病例已改变。")
    support=space.index.tobytes()
    st.write(owner/"request.json",cfg)
    st.write(owner/"support.u32",support)
    st.write(owner/"influence.json",influence_input.signature(cfg,support))
    paths=[]
    for j,seed in enumerate(group):
        path=owner/"staging"/records.identifier()
        path.mkdir(parents=True)
        part=st.segment_config(cfg,j)
        check(part["seed"]==seed,"分量运行种子不一致。")
        st.write(path/"request.json",part)
        paths.append(path)
    return owner,paths,cfg


def _gaps(keys,existing):
    group=[]
    for seed in keys:
        if seed not in existing:group.append(seed)
        if group and (len(group)==25 or seed in existing):
            yield group
            group=[]
    if group:yield group


def budget(space,missing):
    # Worst case at this support: all insertions unique. Keep a second
    # working set for the prequeued next field and writing the current field.
    spec=space.capacity
    full=16*(space.ctx.n+1)
    one=spec["segment_bytes"]+8*len(space.index)+(1<<20)
    scratch=3*(full+spec["segment_bytes"]+space.ctx.n*3)+(64<<20)
    return dict(new_segments=missing,gpu_extra=spec["gpu_bytes"],storage_max=missing*one,
                scratch_max=scratch if missing else 0,columns=len(space.index),
                components=24*space.spots,photons_per_segment=space.segment_photons)


@contextmanager
def claim(space):
    # Prevent multiple submitters from claiming the same histories.
    root=directory(space,create=True)
    path=root/".acquire.lock"
    if not os.path.lexists(path):
        try:st.write(path,b"0")
        except FileExistsError:pass
    check(path.resolve()==path and records.regular(path).stat().st_nlink==1,"采集锁文件无效。")
    # Kernel-owned locks are released even after an aborted desktop session.
    with path.open("r+b") as f:
        try:
            if os.name=="nt":
                import msvcrt
                msvcrt.locking(f.fileno(),msvcrt.LK_NBLCK,1)
            else:
                import fcntl
                fcntl.flock(f,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except OSError as exc:
            raise ValueError("本方案已有分量采集任务。") from exc
        yield root


@contextmanager
def _collection(root):
    """Allow Windows time to release WSL handles without masking a launch error."""
    # Keep the 64-digit result key off the WSL working path. Without
    # extended paths Win32 cannot remove Geant4's long table names.
    check(root.parent.name==CACHE and re.fullmatch("[0-9a-f]{64}",root.name) and
          root.is_dir() and root.resolve()==root,"分量临时目录归属无效。")
    scratch=tempfile.TemporaryDirectory(dir=root.parent,prefix=".collect-")
    original=None
    try:
        yield scratch.name
    except BaseException as exc:
        original=exc
        raise
    finally:
        for delay in (0.,.05,.15,.4,1.,2.):
            if delay:time.sleep(delay)
            try:
                scratch.cleanup()
                break
            except OSError as err:
                if getattr(err,"winerror",None) in (5,32,145) and delay<2.:continue
                if original is None:raise
                if hasattr(original,"add_note"):
                    original.add_note("分量临时目录未完全释放。"+str(err))
                break


def acquire(space,keys,*,report,attach=lambda path:None,stopped=lambda:False):
    import workbench
    class Capture(workbench._CTSession):
        driver_mode="--influence"

    check(keys and keys==seeds(keys[0],len(keys)),"采集序列不能重复或更改历史顺序。")
    with claim(space) as root:
        existing={}
        for k in keys:
            if stopped():raise workbench.Cancelled()
            entry=segment(space,k,optional=True)
            if entry:existing[k]=entry
        if existing:report(len(existing),len(keys),0,"已复核历史分量。")
        estimates=budget(space,len(keys)-len(existing))
        if estimates["new_segments"]:
            def capacity():
                check(shutil.disk_usage(root).free>=estimates["scratch_max"]+budget(space,1)["storage_max"],
                      "保存下一段的可用空间不足，已核验的历史下次可继续使用。")
            capacity()
        engines={r["engine"] for r in existing.values()}
        check(len(engines)<=1,"已有分量使用不同计算程序，不能混合。")
        for group in _gaps(keys,existing):
            if stopped():raise workbench.Cancelled()
            with _collection(root) as temp:
                owner,paths,cfg=_prepare(Path(temp),space,group)
                attach(owner)
                try:
                    with Capture() as submit:
                        for i,path in enumerate(paths):
                            if stopped():raise workbench.Cancelled()
                            capacity()
                            def status(percent,message):
                                report(len(existing),len(keys),percent,message)
                            submit(path,status,paths[i+1] if i+1<len(paths) else None)
                            if stopped():raise workbench.Cancelled()
                            record=publish(space,path,st.segment_config(cfg,i),
                                           expected_engine=next(iter(engines),None))
                            engines.add(record["engine"])
                            check(len(engines)==1,"程序版本不同，禁止混用已采集的分量。")
                            existing[group[i]]=record
                            report(len(existing),len(keys),0,"已复核本段全网格与分量。")
                            # Keep logs and the shared geometry link until the worker
                            # exits. Release only this field's private scratch copies.
                            for name in ("scored-blocks.f64","components.u32","components.f64",
                                         "rounding.f64","deposits.u32","ct-material.u8","ct-target.bits"):
                                records.regular(path/"gpu"/name).unlink()
                finally:attach(None)
        return [existing[k] for k in keys]
