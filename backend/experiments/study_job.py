"""Durable accumulation, publication and replay of a single scoring grid.

The only commit point is longjob.HEAD. Each checkpoint refers to immutable
chunks. A crash can leave unreferenced chunks, never half a counted block.
The final archive is assembled once, with deterministic ZIP headers so that
publication can be retried if interrupted.
"""
from __future__ import annotations

import csv
import hashlib
import io
import json
import math
import os
import shutil
import zipfile
from concurrent.futures import ThreadPoolExecutor
from contextlib import nullcontext

import numpy as np

import dosegrid
import measure
import paired
import records
import scoring
import settings as st
import study_measure as analysis
import study_regions as regions
import study_profiles
from settings import check,read,write,sha

ENERGY="energy.f64"
SIGNALS="signals.f64"
BLOCKS="blocks.f64"
LEDGER="ledger.json"
PROOF="proofs.zip"
SAMPLES="beam-sampling.csv"
MASS="dose-grid-mass.f64"
INDEX="study-index.i32"
SCHEMA="single-grid-1"
_HASH_PARALLEL_BYTES=32<<20
_HASH_TASK_BYTES=256<<10
_COPY_BYTES=2<<20


def file(path,size=None):
    path=records.regular(path)
    check(size is None or path.stat().st_size==size,"计分文件大小不正确。")
    return path


def array(path,shape,dtype="<f8"):
    return np.memmap(file(path,math.prod(shape)*np.dtype(dtype).itemsize),
                     dtype=dtype,mode="r",shape=shape)


def output(path,data,dtype="<f8"):
    with path.open("xb") as fp:
        np.asarray(data,dtype=dtype).tofile(fp)


def zip_entry(dest,key,data,compress=True):
    entry=zipfile.ZipInfo(key)
    entry.compress_type=zipfile.ZIP_DEFLATED if compress else zipfile.ZIP_STORED
    dest.writestr(entry,data)


def save_proof(folder,archive):
    """Preserve small transport evidence, avoiding CT and duplicated fields."""
    with zipfile.ZipFile(archive,"x") as dest:
        for path in sorted(folder.iterdir()):
            if path.suffix in (".csv",".log",".txt",".json") and path.name!="phantom.json":
                zip_entry(dest,path.name,file(path).read_bytes())
        for key in ("request.json","build.log","driver-errors.log","driver.log"):
            if (folder.parent/key).exists():
                zip_entry(dest,"launch/"+key,file(folder.parent/key).read_bytes())


def close(a,b):
    return math.isclose(float(a),float(b),rel_tol=1.e-8,abs_tol=1.e-12)


def audit(ctx,part,arm,folder,info):
    measure.check_ct_geometry(folder,ctx.g,ctx.case,required=True)
    check(sha(file(folder/"ct-target.bits"))==sha(ctx.case/"gtv.bits")
          and read(file(folder/"dose-grid.json"))==ctx.spec,
          "输运使用的靶区或计分几何有误。")
    check(not any((folder/name).exists() for name in
                  (ENERGY,"dose-grid-energy.f64","gtv-blocks.csv","site-blocks.csv")),
          "仅选定网格计分时出现了冗余计分。")
    log=file(folder/"run.log").read_text(encoding="utf8",errors="replace")
    trace=measure.line_values(log,"scored_cells=")
    tail=measure.line_values(log,"mode=")
    n=info["blocks"]
    check(int(trace["scored_cells"])==ctx.n and int(trace["scored_blocks"])==n
          and int(trace["other_grid_cells"])==0
          and int(trace["block_bytes"])==scoring.launch_bytes(ctx.spec,part["packets"]),
          "计分网格内存、批数或模式不符。")
    rows=st.columns(file(folder/"batches.csv"))
    events=1 if arm=="gpu" else paired.SIZE
    check(len(rows)==n*events and sum(int(r["hits"]) for r in rows)==info["hits"] and
          all(int(r["batch"])==i and all(float(r[k])==0 for k in ("target","within","between"))
              for i,r in enumerate(rows)),"逐批能量日志不完整。")
    total=np.array([float(r["other"]) for r in rows]).reshape(n,events).sum(axis=1)
    check(close(total.sum(),info["total_mev"]),"输运能量总计与合计值不符。")
    return total,trace,float(tail["beam_and_copy_s"])


def read_samples(data,beam,photons):
    """Counts are collected at emission, independent of dose and scoring."""
    import beam_model
    rows=csv.reader(io.StringIO(data.decode("ascii")))
    check(next(rows,None)==["angle_bin","photons"],"射束角度计数表头不符。")
    counts=[]
    for i,row in enumerate(rows):
        check(len(row)==2 and row[0]==str(i) and row[1].isdigit(),"射束角度计数记录错误。")
        counts.append(int(row[1]))
    beam_model.check_samples(beam,counts,photons)
    return counts


def append_arm(ctx,part,arm,folder,info,previous,current,chunk):
    total,trace,seconds=audit(ctx,part,arm,folder,info)
    if "plan" in part:
        read_samples(file(folder/SAMPLES).read_bytes(),part["plan"]["beam"],info["photons"])
    n=info["blocks"]
    raw=array(folder/"scored-blocks.f64",(n,ctx.n+1))
    current.mkdir()
    sums=(np.fromfile(file(previous/ENERGY,8*ctx.n),dtype="<f8") if previous
          else np.zeros(ctx.n,dtype="<f8"))
    signals=[]
    inside=[]
    outside=[]
    with (chunk/(arm+".f64")).open("xb") as dst:
        for row,expected in zip(raw,total):
            check(np.isfinite(row).all() and row.min()>=0 and close(row.sum(),expected),
                  "本批计分能量与输运日志不一致。")
            inside.append(float(row[:-1].sum()))
            outside.append(float(row[-1]))
            sums+=row[:-1]
            signals.append(ctx.values(row[:-1]))
            if ctx.saved_count:ctx.selection(row[:-1]).tofile(dst)
    check(close(math.fsum(inside),trace["scored_MeV"])
          and close(math.fsum(outside),trace["unscored_MeV"])
          and (not ctx.spec["full"] or not any(outside)),
          "网格内外能量与记录不一致。")
    output(current/ENERGY,sums)
    with (current/SIGNALS).open("xb") as dst:
        if previous:
            with file(previous/SIGNALS).open("rb") as src:shutil.copyfileobj(src,dst)
        np.asarray(signals,dtype="<f8").tofile(dst)
    save_proof(folder,chunk/(arm+".zip"))
    write(chunk/(arm+".json"),dict(seed=part["seed"],source=info["source_hash"],
          photons=info["photons"],incident_kev=info["input_kev"],hits=info["hits"],
          device=info["device"],seconds=seconds,inside=inside,outside=outside,
          total_mev=info["total_mev"],raw_sha256=sha(folder/"scored-blocks.f64"),
          blocks_sha256=sha(chunk/(arm+".f64")),proof_sha256=sha(chunk/(arm+".zip")),
          **({"pool_trial":info["pool_trial"]} if "pool_trial" in info else {})))


def checkpoint_data(work,ctx,count,expected=None):
    signals={}
    digests={}
    blocks=sum(st.segment_plan(ctx.cfg)[:count])//paired.SIZE
    for arm in st.modes(ctx.cfg):
        d=records.folder(work,arm,arm)
        signals[arm]=array(d/SIGNALS,(blocks,len(ctx.regions)))
        digests[arm]={ENERGY:sha(file(d/ENERGY,ctx.n*8)),SIGNALS:sha(file(d/SIGNALS))}
    if expected is not None:check(digests==expected,"已提交的累计能量或区域批次已改变。")
    return signals,digests


def _chunk_index(work,status,ctx,*,deep):
    return _chunk_rows(work,status,ctx.cfg,saved_count=ctx.saved_count if deep else None)


def _chunk_rows(work,status,cfg,*,saved_count=None):
    """The first authenticated entry is also available before CT allocation."""
    job=work.parent.parent
    base=records.folder(job,"chunks","chunks")
    refs=status["chunks"]
    check(len(refs)==status["segments"]==len({ref["id"] for ref in refs}),
          "计分段数量或次序有误。")
    for j,ref in enumerate(refs):
        folder=records.folder(base,ref["id"])
        check(read(file(folder/".segment-owner"))==dict(owner=job.name,kind="chunks",id=folder.name),
              "分段文件归属不明。")
        part=st.segment_config(cfg,j)
        entries={}
        for arm in st.modes(cfg):
            meta=file(folder/(arm+".json"))
            expected=ref["digests"][arm]
            # A corrupt oversized file must fail a bounded read before we try
            # to load the JSON. Valid historical metadata has no new size cap.
            if meta.stat().st_size>_COPY_BYTES:
                check(sha(meta)==expected,"分段能量摘要已改变。")
            data=meta.read_bytes()
            check(hashlib.sha256(data).hexdigest()==expected,"分段能量摘要已改变。")
            info=entries[arm]=json.loads(data)
            check(info.get("pool_trial")==status.get("pool_trial"),"检查点的调度模式不一致。")
            check(info["seed"]==part["seed"] and len(info["inside"])==part["packets"]//paired.SIZE,
                  "计分段种子或长度有误。")
            if saved_count is not None:
                check(sha(file(folder/(arm+".zip")))==info["proof_sha256"]
                      and sha(file(folder/(arm+".f64"),8*saved_count*len(info["inside"])))==
                      info["blocks_sha256"],"已提交的逐批数据或输运凭据已改变。")
        yield folder,entries


def chunks(work,status,ctx,deep=True):
    for folder,_ in _chunk_index(work,status,ctx,deep=deep):
        yield folder


def live_limits(ctx):
    # An aggregate maximum has a meaningful horizontal goal line only
    # when every contributing location has the same threshold.
    limits={}
    for site,key in ((False,"region_rse"),(True,"worst_rse")):
        values={r.meta["limit"] for r in ctx.regions
                if (r.meta["role"]=="site")==site and r.meta["limit"] is not None}
        limits[key]=next(iter(values)) if len(values)==1 else None
    return limits


def _checkpoint_status(work,ctx):
    stored=read(file(work/"checkpoint.json"))
    check(stored["schema"]==SCHEMA and stored["signature"]==ctx.signature(),
          "检查点与当前病例或计分区域不符。")
    signals,_=checkpoint_data(work,ctx,stored["segments"],stored["digests"])
    if st.regional_precision(ctx.cfg):
        import lattice_precision_online
        expected=lattice_precision_online.status(ctx,signals,stored["segments"],work=work,stored=stored)
    else:
        expected=analysis.status(ctx,signals,stored["segments"])
    if "live_limits" in stored:
        check(stored["live_limits"]==live_limits(ctx),"实时统计目标与原计分区域不符。")
    check(all(stored[k]==v for k,v in expected.items()),"无法复现原有逐批统计和停止判定。")
    return stored


def _gpu_binding():
    # The sealed driver pins this UUID across launches. Keep only its digest
    # in the private checkpoint, never in reports or historical proof files.
    uid=os.environ.get("LATTICEMC_GPU_UUID")
    return hashlib.sha256(uid.lower().encode("ascii")).hexdigest() if uid else None


def _group_layout(device,flight):
    # Compare only invariant fields, including the policy switches checked
    # again by measure.add_flight_totals during independent final replay.
    check(device and all(k in flight for k in measure.GROUP_LAYOUT),"缺少 GPU 分组调度凭据。")
    return dict(device=device,integral="optical_faces" in flight,
                **{k:flight[k] for k in measure.FLIGHT_LAYOUT if k in flight})


def _saved_group(folder,entry,*,verified=False):
    proof=file(folder/"gpu.zip")
    if not verified:
        check(sha(proof)==entry["proof_sha256"],"已提交的 GPU 输运凭据已改变。")
    try:
        with zipfile.ZipFile(proof) as archive:
            check(archive.namelist().count("run.log")==1,"GPU 运行日志缺失或重复。")
            log=archive.read("run.log").decode("utf8",errors="replace")
    except zipfile.BadZipFile as exc:
        raise ValueError("GPU 输运凭据无法读取，已保留原检查点。") from exc
    check([s for s in log.splitlines() if s.startswith("active_device=")]==
          ["active_device="+entry["device"]],"分段记录与原始 GPU 设备不符。")
    return _group_layout(entry["device"],measure.hybrid_counts(log,grouped=True))


def _first_group(work,status,cfg):
    # Old checkpoints already bind the device and original CUDA log via
    # HEAD -> checkpoint -> gpu.json -> gpu.zip. Never infer them from this PC.
    check(status.get("pool_trial")=="fast-grouped" and status["segments"]>0,
          "原任务缺少 GPU 分组检查点。")
    folder,entries=next(_chunk_rows(work,status,cfg))
    return _saved_group(folder,entries["gpu"])


def _check_binding(status):
    if "gpu_uuid_sha256" in status:
        check(status["gpu_uuid_sha256"] and status["gpu_uuid_sha256"]==_gpu_binding(),
              "计算显卡已更换。请选用原显卡并重新检查环境后续算，原进度已保留。")


def check_resume_device(work,status,cfg,environment):
    _check_binding(status)
    original=_first_group(work,status,cfg)
    # The unsealed development driver has no structured capabilities.
    # Its archived evidence is still checked on restore and before commit.
    if "gpu" in environment or "device" in environment:
        current=environment.get("device")
        check(isinstance(current,dict) and current.get("name")==original["device"]
              and current.get("sms")==original["sms"],
              "当前显卡型号或 SM 数量与原 GPU 分组任务不同，请换回原显卡续算。原进度已保留。")


def verify_checkpoint(work,ctx):
    """Deep validation remains mandatory on resume, even without publication."""
    stored=_checkpoint_status(work,ctx)
    layout=None
    for folder,entries in _chunk_index(work,stored,ctx,deep=True):
        if st.flight(ctx.cfg)=="grouped":
            current=_saved_group(folder,entries["gpu"],verified=True)
            check(layout is None or layout==current,"旧检查点混用了不同的 GPU 设备或分组调度，不能续算。")
            layout=current
    return stored


def _ordinary_status(ctx,signals,prior,digests,part):
    # Increment just the two new rows for uniform fixed runs. A 150-packet
    # tail, custom sizes and adaptive runs still use the full replay.
    count=prior["segments"]+1
    if (ctx.cfg["adaptive"] or part["packets"]!=100 or
            ctx.cfg["scoring"].get("segment_packets",100)!=100):
        return analysis.status(ctx,signals,count)
    from lattice_precision_live import LiveRSE
    live=getattr(ctx,"_fixed_rse",None)
    if live is None or count==1:
        live=ctx._fixed_rse=LiveRSE(ctx)
    hashes={arm:entry[SIGNALS] for arm,entry in digests.items()}
    return live.extend(ctx,signals,count,prior,hashes,fixed=True)


def add(work,ctx,segment,previous,*,pool_trial=None):
    import longjob
    prior=read(file(previous/"checkpoint.json")) if previous else dict(segments=0,chunks=[])
    index=prior["segments"]
    if previous:
        check(prior["signature"]==ctx.signature(),"累计网格设置改变。")
        checkpoint_data(previous,ctx,index,prior["digests"])
    part=st.segment_config(ctx.cfg,index)
    check(read(file(segment/"request.json"))==part,"分段参数与请求不匹配。")
    devices={arm:measure.execution(records.folder(segment,arm,arm),part,arm,ctx.case,ctx.g,
                                   geometry_check=ctx.geometry_check)
             for arm in st.modes(ctx.cfg)}
    check(all(info.get("pool_trial")==pool_trial for info in devices.values()) and
          (not previous or pool_trial==prior.get("pool_trial")),"分段调度模式与任务不符。")
    layout=None
    if st.flight(ctx.cfg)=="grouped":
        gpu=devices["gpu"]
        layout=_group_layout(gpu["device"],gpu["flight"])
        if previous:
            _check_binding(prior)
            check(layout==_first_group(previous,prior,ctx.cfg),
                  "本段 GPU 设备或分组调度与原任务不同，未提交本段。请换回原显卡续算。")
    paired.verify_sources(segment,devices)
    chunk=longjob._fresh(work.parent.parent,"chunks")
    for arm,info in devices.items():
        append_arm(ctx,part,arm,segment/arm,info,previous/arm if previous else None,work/arm,chunk)
    if layout is not None:
        # Verify the archived bytes as well. The staging log may have changed
        # between execution() and save_proof(); a mismatch must never reach HEAD.
        check(_saved_group(chunk,read(file(chunk/"gpu.json")))==layout,
              "保存期间 GPU 设备或调度记录发生改变，未提交本段。")
    for sub in chunk.iterdir():
        with file(sub).open("r+b") as fp:os.fsync(fp.fileno())
    ref=dict(id=chunk.name,digests={arm:sha(chunk/(arm+".json")) for arm in devices})
    signals,digests=checkpoint_data(work,ctx,index+1)
    if st.regional_precision(ctx.cfg):
        import lattice_precision_online
        status=lattice_precision_online.status(ctx,signals,index+1,work=work,prior=prior,ref=ref,
                                               digests=digests)
    else:
        status=_ordinary_status(ctx,signals,prior,digests,part)
    if pool_trial:status["pool_trial"]=pool_trial
    if layout is not None and (binding:=_gpu_binding()):
        status["gpu_uuid_sha256"]=binding
    status.update(schema=SCHEMA,signature=ctx.signature(),digests=digests,chunks=[*prior["chunks"],ref],
                  live_limits=live_limits(ctx))
    write(work/"checkpoint.json",status)
    return status


def _hash_pool(size):
    # Large hashlib updates release the GIL. Use no workers for small archives.
    cpus=getattr(os,"process_cpu_count",os.cpu_count)
    if size>=_HASH_PARALLEL_BYTES and (cpus() or 1)>2:
        return ThreadPoolExecutor(max_workers=2,thread_name_prefix="study-sha")
    return nullcontext()


class _BlockDigests:
    """Check both the segment and concatenation in the original byte order.

    Only one immutable buffer per pair of workers is in flight. The next
    read/write or dose computation can overlap this work, but no second
    update is scheduled on either hash before both previous ones finish.
    """
    def __init__(self,pool):
        self.pool=pool
        self.whole=hashlib.sha256()
        self.part=hashlib.sha256()
        self.pending=()

    def _wait(self):
        for future in self.pending:
            future.result()
        self.pending=()

    def update(self,data):
        # A large archive may still consist of many tiny region-only rows.
        # Drain a pending large update before any inline tail updates.
        if self.pending:self._wait()
        if self.pool is None or memoryview(data).nbytes<_HASH_TASK_BYTES:
            self.whole.update(data)
            self.part.update(data)
        else:
            self.pending=(self.pool.submit(self.whole.update,data),
                          self.pool.submit(self.part.update,data))

    def end_segment(self,expected):
        self._wait()
        check(self.part.hexdigest()==expected,"逐批保存文件摘要不一致。")
        self.part=hashlib.sha256()


def _copy_checked(path,out,size,digest):
    copied=0
    with path.open("rb") as src:
        while data:=src.read(_COPY_BYTES):
            copied+=len(data)
            check(copied<=size,"计分段文件在读取过程中增长。")
            digest.update(data)
            check(out.write(data)==len(data),"计分归档写入不完整。")
    check(copied==size,"计分段文件读取不完整。")


def _assemble_blocks(dest,ctx,folders,arm,blocks):
    """Validate the actual bytes being copied, including the empty compact chunks."""
    with _hash_pool(8*ctx.saved_count*blocks) as pool, (dest/BLOCKS).open("xb") as out, \
            zipfile.ZipFile(dest/PROOF,"x") as archive:
        digest=_BlockDigests(pool)
        for i,(chunk,entries) in enumerate(folders):
            info=entries[arm]
            size=8*ctx.saved_count*len(info["inside"])
            _copy_checked(file(chunk/(arm+".f64"),size),out,size,digest)
            digest.end_segment(info["blocks_sha256"])
            proof=file(chunk/(arm+".zip"))
            entry=zipfile.ZipInfo(f"{i:06d}.zip")
            entry.compress_type=zipfile.ZIP_STORED
            entry.file_size=proof.stat().st_size
            checksum=hashlib.sha256()
            with archive.open(entry,"w") as stream:
                _copy_checked(proof,stream,entry.file_size,checksum)
            check(checksum.hexdigest()==info["proof_sha256"],"已提交的输运凭据已改变。")
        check(out.tell()==8*ctx.saved_count*blocks,"逐批计分文件长度与任务不符。")
        return digest.whole.hexdigest()


def publish_arm(root,ctx,work,folders,arm,blocks,*,expected_digests):
    dest=root/arm
    dest.mkdir()
    for name in (ENERGY,SIGNALS):
        shutil.copyfile(file(work/arm/name),dest/name)
    files={name:sha(file(dest/name)) for name in (ENERGY,SIGNALS)}
    check(files==expected_digests,"已复制的能量或区域信号与检查点不符。")
    entries=[metadata[arm] for _,metadata in folders]
    blocks_sha=_assemble_blocks(dest,ctx,folders,arm,blocks)
    if not ctx.saved_count:(dest/BLOCKS).unlink()
    energy=array(dest/ENERGY,(ctx.n,))
    with (root/(arm+".f32")).open("xb") as target:
        for i in range(0,ctx.n,2**20):
            span=slice(i,i+2**20)
            dose=energy[span]*(analysis.factor(ctx.cfg)/blocks)/ctx.grams[span]
            dose.astype("<f4").tofile(target)
    files[PROOF]=sha(file(dest/PROOF))
    # replay() below independently rereads the destination and checks this hash.
    if ctx.saved_count:files[BLOCKS]=blocks_sha
    write(dest/LEDGER,dict(schema=SCHEMA,signature=ctx.signature(),entries=entries,
                          files=files,dose=sha(root/(arm+".f32"))))


def rows(archive,key):
    return list(csv.DictReader(io.StringIO(archive.read(key).decode("utf-8-sig"))))


def replay_proof(data,ctx,arm,part,entry,samples=None,flight_totals=None):
    """Re-establish source pairing and independently check each block total."""
    check(hashlib.sha256(data).hexdigest()==entry["proof_sha256"],"计算凭据摘要不匹配。")
    with zipfile.ZipFile(io.BytesIO(data)) as archive:
        check(json.loads(archive.read("launch/request.json"))==part
              and json.loads(archive.read("dose-grid.json"))==ctx.spec
              and json.loads(archive.read("ct-geometry.json"))["case_digest"]==sha(ctx.case/"case.json")
              and archive.read("centers.txt")==st.centers_text(part["points"]),
              "计分分段几何或球心不一致。")
        if "point_targets" in part:
            check(archive.read("point-targets.txt")==st.targets_text(part["point_targets"]),
                  "保存的靶区分组已改变。")
        if "plan" in part:
            import layout_model
            check(archive.read("apertures.txt")==layout_model.source_text(part["plan"]),
                  "保存的束径与方案不符。")
        # Old proofs predate the counters. Never synthesize observed counts
        # from nominal weights, including when resuming a legacy checkpoint.
        if SAMPLES in archive.namelist():
            check("plan" in part and archive.namelist().count(SAMPLES)==1,"意外的射束采样记录。")
            counts=read_samples(archive.read(SAMPLES),part["plan"]["beam"],entry["photons"])
            if samples is not None:
                if not samples:samples.extend([0]*len(counts))
                for i,n in enumerate(counts):samples[i]+=n
        elif "plan" in part:
            check(not {"angular_weights","tilts"}.intersection(part["plan"]["beam"]),"缺少旋转路径的采样凭据。")
        if part["spectrum"]!="mono":
            check(archive.read("spectrum.csv")==st.incident_spectrum(part),"归档入射能谱不一致。")
        table=rows(archive,"packet-hashes.csv")
        batches=rows(archive,"batches.csv")
        log=archive.read("run.log").decode("utf8",errors="replace")
        pooled=any(line.startswith("pool_width=") for line in log.splitlines())
        trial=entry.get("pool_trial")
        large=any(line.startswith("ct_large=") for line in log.splitlines())
        accelerated=any(line.startswith("ct_accel=") for line in log.splitlines())
        required=st.RESIDENT_FLIGHTS.get(st.flight(part))
        check(not required or trial==required,"常驻加速的归档凭据不完整。")
        if st.flight(part) in ("hybrid","grouped"):
            evidence=measure.hybrid_counts(log,grouped=st.flight(part)=="grouped")
            if flight_totals is not None:
                measure.add_flight_totals(flight_totals,evidence)
        else:
            check("hybrid_soft=" not in log and "flight_mode=hybrid" not in log
                  and measure.no_grouped_evidence(log),
                  "归档中的综合加速计数与任务不符。")
        check(("pool-blocks.csv" in archive.namelist())==pooled==(trial is not None and trial!="fixed")
              and large==(trial in st.LARGE_TRIALS) and accelerated==(trial in st.CT_ACCELERATION),
              "粒子池凭据缺失或多余。")
        if pooled or large or accelerated:
            check(arm=="gpu" and part["engine"]=="gpu" and not part["adaptive"]
                  and part["phantom"]=="case" and "scoring_grid" in part
                  and (accelerated or part.get("case_id")=="ctsynthetic"),
                  "粒子池凭据与任务不符。")
            width=1
            if pooled:
                width=measure.check_pool(log,rows(archive,"series.csv"),rows(archive,"series-control.csv"),
                                         rows(archive,"pool-blocks.csv"),entry["photons"],part["packets"]//paired.SIZE)
            check(trial==measure.pool_trial(log,width)!="diagnostic" and
                  st.flight(part)==st.session_flight(trial),
                  "归档调度或随机流有误。")
    value=paired.INITIAL
    packets=part["packets"]
    hashes=[]
    for j,r in enumerate(table,1):
        h=int(r["source_hash"])
        check(0<h<=paired.MASK and int(r["packet"])==j,"光子包次序有误。")
        value=((value^h)*paired.PRIME)&paired.MASK
        hashes.append(h)
    tail=measure.line_values(log,"mode=")
    trace=measure.line_values(log,"scored_cells=")
    length=packets//paired.SIZE
    if "plan" in part and arm=="cpu":
        audit=measure.line_values(log,"geant4_checked_primaries=")
        check(int(audit["geant4_checked_primaries"])==entry["photons"],"缺少 Geant4 逐光子核验记录。")
    check(len(hashes)==packets and str(value)==entry["source"]==tail["source_hash"]
          and part["seed"]==entry["seed"]==int(tail["source_seed"])
          and int(tail["transport_seed"])==st.seed2(part["seed"])
          and int(tail["photons"])==entry["photons"]==packets*st.photons_per_packet(part["points"])
          and int(tail["hits"])==entry["hits"] and int(tail["input_kev"])==entry["incident_kev"]
          and float(tail["beam_and_copy_s"])==entry["seconds"]
          and len(entry["inside"])==len(entry["outside"])==int(trace["scored_blocks"])==length
          and int(trace["scored_cells"])==ctx.n and int(trace["other_grid_cells"])==0
          and close(trace["scored_MeV"],math.fsum(entry["inside"]))
          and close(trace["unscored_MeV"],math.fsum(entry["outside"]))
          and close(tail["MeV"],entry["total_mev"]),"累计输运日志无法复算。")
    width=1 if arm=="gpu" else paired.SIZE
    check(len(batches)==length*width and sum(int(b["hits"]) for b in batches)==entry["hits"],
          "计分批次或命中数不匹配。")
    for j,(a,b) in enumerate(zip(entry["inside"],entry["outside"])):
        check(a>=0 and b>=0 and (not ctx.spec["full"] or b==0)
              and close(a+b,math.fsum(float(t["other"]) for t in batches[j*width:(j+1)*width])),
              "保存的每批能量与输运记录不匹配。")
    return hashes


def selected_indices(ctx,ids):
    if ctx.saved is None:return ids
    idx=np.searchsorted(ctx.saved,ids)
    if np.any(idx>=ctx.saved_count) or not np.array_equal(ctx.saved[idx],ids):return None
    return idx


def _check_block_rows(ctx,raw,signals,entries,digest):
    count=ctx.saved_count
    sums=np.zeros(count,dtype="f8")
    masks=[(r,selected_indices(ctx,r.ids)) for r in ctx.regions if len(r.ids)]
    i=0
    for entry in entries:
        for total in entry["inside"]:
            row=raw[i]
            digest.update(row)
            check(np.isfinite(row).all() and row.min()>=0 and
                  (row.sum()<=total or close(row.sum(),total)),"保存的逐批体素能量有误。")
            sums+=row
            for r,idx in masks:
                if idx is None:continue
                v=row[idx]
                if r.fraction is not None:v=v*r.fraction
                check(close(v.sum(),signals[i,r.meta["index"]]),"区域汇总与逐批体素不符。")
            i+=1
        digest.end_segment(entry["blocks_sha256"])
    check(i==len(raw),"累计批数与逐批体素不符。")
    return sums


def replay_blocks(ctx,folder,signals,entries,energy,dose,expected_sha):
    count=ctx.saved_count
    if not count:
        check(not os.path.lexists(folder/BLOCKS),"精简归档不应包含逐批体素。")
        empty=hashlib.sha256(b"").hexdigest()
        check(expected_sha is None and all(e.get("blocks_sha256")==empty for e in entries),
              "精简归档的空分段摘要不符。")
        return
    raw=array(folder/BLOCKS,(len(signals),count))
    with _hash_pool(raw.nbytes) as pool:
        digest=_BlockDigests(pool)
        sums=_check_block_rows(ctx,raw,signals,entries,digest)
        check(digest.whole.hexdigest()==expected_sha,"计分归档摘要不符。")
    if energy is not None:
        check(np.array_equal(sums,ctx.selection(energy)),"逐批累加不能复现已保存能量。")
    reconstructed=sums*(analysis.factor(ctx.cfg)/len(signals))/ctx.selection(ctx.grams)
    check(np.array_equal(reconstructed.astype("<f4"),ctx.selection(dose)),"逐批体素与最终剂量不同。")


def replay_arm(root,ctx,arm):
    folder=records.folder(root,arm,arm)
    ledger=read(file(folder/LEDGER))
    check(ledger["schema"]==SCHEMA and ledger["signature"]==ctx.signature(),
          "计分档案与配置不符。")
    entries=ledger["entries"]
    check(len({row.get("pool_trial") for row in entries})<=1,"归档混用了不同调度模式。")
    plan=st.segment_plan(ctx.cfg)
    check(0<len(entries)<=len(plan),"累计分段数异常。")
    n=sum(plan[:len(entries)])//paired.SIZE
    expected={ENERGY,SIGNALS,PROOF}|({BLOCKS} if ctx.saved_count else set())
    check(set(ledger["files"])==expected,"归档文件清单无效。")
    energy=None
    for name in expected:
        if name==BLOCKS:continue  # Checked during the numerical replay.
        if name==ENERGY and not ctx.cfg["save_grid"] and not os.path.lexists(folder/name):continue
        check(sha(file(folder/name))==ledger["files"][name],"计分归档摘要不符。")
        if name==ENERGY:energy=array(folder/name,(ctx.n,))
    dose_file=root/(arm+".f32")
    dose=array(dose_file,(ctx.n,),"<f4")
    check(sha(dose_file)==ledger["dose"] and np.isfinite(dose).all() and dose.min()>=0,
          "最终剂量摘要或内容有误。")
    signals=array(folder/SIGNALS,(n,len(ctx.regions)))
    samples=[]
    flight_totals={}
    with zipfile.ZipFile(file(folder/PROOF)) as archive:
        check(archive.namelist()==[f"{j:06d}.zip" for j in range(len(entries))],"归档分段有误。")
        hashes=[replay_proof(archive.read(key),ctx,arm,st.segment_config(ctx.cfg,i),entries[i],samples,flight_totals)
                for i,key in enumerate(archive.namelist())]
    inside=math.fsum(v for e in entries for v in e["inside"])
    outside=math.fsum(v for e in entries for v in e["outside"])
    check(close(inside+outside,math.fsum(e["total_mev"] for e in entries)),"网格总能量无法复算。")
    if energy is not None:
        check(close(energy.sum(),inside) and np.isfinite(energy).all() and energy.min()>=0.,
              "累计能量值或总和有误。")
        for i in range(0,ctx.n,2**20):
            span=slice(i,i+2**20)
            expected_dose=energy[span]*(analysis.factor(ctx.cfg)/n)/ctx.grams[span]
            check(np.array_equal(expected_dose.astype("<f4"),dose[span]),"累计能量对应的剂量有误。")
    else:
        check(math.isclose(float(np.sum(dose*ctx.grams))*n/analysis.factor(ctx.cfg),
                           inside,rel_tol=1.e-7,abs_tol=1.e-24),"剂量图还原的总能量不匹配。")
    replay_blocks(ctx,folder,signals,entries,energy,dose,ledger["files"].get(BLOCKS))
    info=dict(blocks=n,photons=sum(e["photons"] for e in entries),packets=n*paired.SIZE,
        device=entries[0]["device"],hits=sum(e["hits"] for e in entries),
        dose_sha256=ledger["dose"],energy_sha256=ledger["files"][ENERGY],
        ledger_sha256=sha(folder/LEDGER),scored_mev=inside,unscored_mev=outside,
        transport_s=math.fsum(e["seconds"] for e in entries),dose_max=float(dose.max()))
    if flight_totals:
        measure.check_optical_geometry(flight_totals,ctx.case,ctx.meta,ctx.spec)
        info["flight"]=dict(mode=st.flight(ctx.cfg),**flight_totals)
    if samples:
        info["beam_sampling"]=dict(photons=sum(samples),counts=samples)
    return info,dose,signals,hashes


def replay(root,ctx):
    cfg=ctx.cfg
    check(read(file(root/"request.json"))==cfg,"计分归档输入已改变。")
    version=read(file(root/"version.json"))
    check(version["input_digest"]==sha(root/"request.json")
          and version["case_digest"]==sha(ctx.case/"case.json")
          and version["geometry_sha256"]==ctx.spec["geometry_sha256"],"计分输入摘要与归档不符。")
    check(np.array_equal(array(root/MASS,(ctx.n,)),ctx.grams),"剂量网格质量无法复算。")
    if ctx.mode=="standard":
        check(file(root/INDEX,4*ctx.saved_count).read_bytes()==ctx.saved.tobytes(),
              "逐批体素索引已改变。")
    else:check(not os.path.lexists(root/INDEX),"出现意外的逐批索引。")
    devices,maps,signals={},{},{}
    reference=None
    for arm in st.modes(cfg):
        devices[arm],maps[arm],signals[arm],hashes=replay_arm(root,ctx,arm)
        check(reference is None or hashes==reference,"两端的光子包不匹配。")
        reference=hashes
    if len(devices)==2:
        check(devices["cpu"].get("beam_sampling")==devices["gpu"].get("beam_sampling"),
              "两端实际射束角度计数不一致。")
    if st.regional_precision(cfg):
        import lattice_precision_online
        status=lattice_precision_online.status(ctx,signals,len(reference),root=root)
    else:
        status=analysis.status(ctx,signals,len(reference))
    check(status["packets"]==cfg["packets"] or cfg["adaptive"] and status["met"],
          "未达到停止条件或固定包数。")
    for info in devices.values():
        info["met"]=status["met"] if cfg["adaptive"] else None
        check(info["photons"]==status["photons"],"分段合计光子数异常。")
    stats,ratios=analysis.readings(ctx,signals,maps)
    gtv=stats[ctx.union.meta["index"]]
    diff=(gtv["stats"] or {}).get("difference") or {}
    result=dict(schema=SCHEMA,version=version["version"],config=cfg,
                geometry=ctx.g,grid=ctx.spec,storage=ctx.mode,cost=ctx.cost,devices=devices,
                paired=len(devices)==2,block_packets=paired.SIZE,status=status,
                locations=stats,ratios=ratios,change_pct=diff.get("pct") if gtv["state"]=="full" else None,
                units="µGy / 10⁶ incident photons",order="xyz-z-fastest-little-endian")
    if "source_ledger" in version:
        import research_trace
        check(version["source_ledger"]==research_trace.SCHEMA,"不支持此光源与归一化记录版本。")
        result["source_ledger"]=research_trace.lattice(cfg,status)
    if "dose_profiles" in version:
        check(version["dose_profiles"]==study_profiles.SCHEMA,"不支持此连线分析版本。")
        result["profiles"]=study_profiles.from_archive(root,result,maps,ctx.grams)
    return result


def table_bytes(result):
    buffer=io.StringIO(newline="")
    data=analysis.csv_rows(result)
    writer=csv.DictWriter(buffer,fieldnames=list(data[0]),lineterminator="\n")
    writer.writeheader()
    writer.writerows(data)
    return buffer.getvalue().encode("utf-8-sig")


def finish(root,cases,cfg,work,ctx=None):
    if ctx is None:ctx=regions.Context(cases,cfg,stable=dosegrid.volume_v2(root))
    # Validate all metadata first. Raw chunks and proofs are then checked
    # inline in _assemble_blocks, before any completed ledger can be published.
    status=_checkpoint_status(work,ctx)
    folders=list(_chunk_index(work,status,ctx,deep=False))
    output(root/MASS,ctx.grams)
    if ctx.mode=="standard":output(root/INDEX,ctx.saved,"<i4")
    for arm in st.modes(cfg):
        publish_arm(root,ctx,work,folders,arm,status["blocks"],
                    expected_digests=status["digests"][arm])
    result=replay(root,ctx)
    check(all(status[k]==v for k,v in result["status"].items()),"归档不能重现检查点。")
    write(root/"measurement.json",result)
    write(root/"positions.csv",table_bytes(result))
    if "profiles" in result:write(root/"profiles.csv",study_profiles.csv_bytes(result["profiles"]))
    return result


def validate_result(root,cases):
    cfg=st.validated(read(file(root/"request.json")),cases)
    check("scoring" in cfg,"缺少计分配置。")
    ctx=regions.Context(cases,cfg,stable=dosegrid.volume_v2(root))
    result=replay(root,ctx)
    if "profiles" in result:
        check(file(root/"profiles.csv").read_bytes()==study_profiles.csv_bytes(result["profiles"]),
              "近邻峰谷或梯度表与剂量数据不一致。")
    check(file(root/"measurement.json").read_bytes()==st.canonical(result)
          and file(root/"positions.csv").read_bytes()==table_bytes(result),
          "计分读数或导出表格与原始数据不同。")
    return result


def recalculate(root,cases,selection):
    """New whole dose cells, with an SE only if every block is available."""
    result=records.verify(root,cases)
    check(result.get("schema")==SCHEMA,"该归档不支持逐批体素重算。")
    ctx=regions.Context(cases,result["config"],stable=dosegrid.volume_v2(root))
    mask=np.asarray(selection)
    check(mask.shape==ctx.shape and mask.dtype==np.bool_ and mask.any(),
          "请选择计分范围内的非空三维布尔掩膜。")
    ids=np.flatnonzero(mask)
    grams=float(ctx.grams[ids].sum())
    idx=selected_indices(ctx,ids)
    values={}
    series={}
    for arm in st.modes(ctx.cfg):
        dose=array(root/(arm+".f32"),(ctx.n,),"<f4")
        values[arm]=float(np.sum(dose[ids]*ctx.grams[ids])/grams)
        if idx is not None:
            data=array(root/arm/BLOCKS,(result["status"]["blocks"],ctx.saved_count))
            series[arm]=np.array([row[idx].sum() for row in data])*analysis.factor(ctx.cfg)/grams
            check(math.isclose(values[arm],float(series[arm].mean()),rel_tol=1.e-7,abs_tol=1.e-43),
                  "新增区域的逐批读数与剂量图不符。")
    return dict(cells=len(ids),grams=grams,mean=values,complete_blocks=bool(series),
                statistics=paired.summary(series,result["paired"],keep_blocks=False) if series else None)
