"""Paired comparisons for the 33-site native CT large-sample study.

Use an independent segment (one source seed, two score blocks) as the unit
for standard errors. Never pool photons between algorithms.
"""
import argparse
from collections import Counter
import hashlib
import io
import json
import math
from pathlib import Path
import sys
import zipfile

import numpy as np
from scipy.stats import t

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import longjob
import measure
import records
import settings as st
import study_job as sj
import study_measure as sm
import study_regions
import accuracy_stats
from flight_results import material_interfaces

check=st.check


def path(root,mode,packets):
    meta=st.read(root/f"{mode}-{packets}.json")
    folder=root/"results"/meta["job"]
    check(meta["mode"]==mode and meta["packets"]==packets and
          folder.resolve().parent==(root/"results").resolve(),"Invalid arm directory")
    return folder


def estimate(samples):
    avg=float(np.mean(samples))
    check(avg>0 and np.isfinite(samples).all(),"Empty signal")
    return dict(mean=avg,rse_pct=100*float(np.std(samples,ddof=1))/math.sqrt(len(samples))/avg)


def paired(x,y):
    check(len(x)==len(y)>1 and np.mean(x)>0,"Need matching seed pairs")
    ratio=np.mean(y)/np.mean(x)
    residual=y-ratio*x
    se=np.std(residual,ddof=1)/np.mean(x)/math.sqrt(len(x))
    delta=(ratio-1)*100
    radius=100*t.ppf(.975,len(x)-1)*se
    return dict(change_pct=float(delta),se_pct=float(100*se),
                ci95=[float(delta-radius),float(delta+radius)])


def paired_t_flag(x,y,critical):
    # Test zero mean paired difference. Comparing without division also
    # flags constant nonzero differences and leaves identical arrays unflagged.
    diff=y-x
    return abs(np.mean(diff))*math.sqrt(len(diff))>critical*np.std(diff,ddof=1)


def site_summary(regions,n,reference,candidate):
    sites={k:v for k,v in regions.items() if "/" in k}
    check(len(sites)==165,"Unexpected number of local sites")
    # Family-wise two-sided 5% screen within one pairing. Failure to flag
    # a site does not establish equivalence to Geant4.
    critical=float(t.ppf(1-.05/(2*len(sites)),n-1))
    worst=max(sites,key=lambda k:abs(sites[k]["change_pct"]))
    significant=[k for k,v in sites.items() if abs(v["change_pct"])>critical*v["se_pct"]]
    paired_flags=[k for k in sites if paired_t_flag(reference[k],candidate[k],critical)]
    return dict(largest_absolute_change=worst,
                over_five_pct=[k for k,v in sites.items() if abs(v["change_pct"])>5],
                bonferroni_critical=critical,bonferroni_flagged=significant,
                paired_t_flagged=paired_flags)


def primary_checks(reference,candidate):
    """Use the same per-seed equivalence test as the CT accuracy protocol."""
    metrics={k:accuracy_stats.compare(reference[k],candidate[k],floor=1e-9,limit=limit)
             for k,limit in (("GTV",1.),("core",2.),("midpoint",3.))}
    return dict(method="paired-seed-fieller",metrics=metrics,
                status=accuracy_stats.overall(m["status"] for m in metrics.values()))


def inspect_proofs(folder,arm,mode,entries):
    sources=hashlib.sha256()
    discrete=hashlib.sha256()
    totals=Counter()
    values=[]
    free=[]
    seeds=[]
    reactions=Counter()
    with zipfile.ZipFile(folder/arm/sj.PROOF) as archive:
        check(len(archive.namelist())==len(entries),"Missing receipts")
        for index,item in enumerate(entries):
            data=archive.read(f"{index:06d}.zip")
            check(hashlib.sha256(data).hexdigest()==item["proof_sha256"],"Corrupt proof")
            seeds.append(item["seed"])
            with zipfile.ZipFile(io.BytesIO(data)) as z:
                log=z.read("run.log").decode(errors="replace")
                packets=sj.rows(z,"packet-hashes.csv")
                check(len(packets)==100 and item["photons"]==1029600 and not any(item["outside"]),
                      "Unexpected workload")
                for row in packets:
                    sources.update(int(row["source_hash"]).to_bytes(8,"little"))
                totals["incident_keV"]+=item["incident_kev"]
                totals["hits"]+=item["hits"]
                if arm=="cpu":
                    values.append(item["seconds"])
                    continue
                check(item.get("pool_trial")== (None if mode=="baseline" else mode),"Mode mismatch")
                line=lambda token:measure.line_values(log,token+"=")
                if mode in st.LARGE_TRIALS or mode in st.CT_ACCELERATION:
                    check(measure.pool_trial(log,1 if mode=="fixed" else 2)==mode,
                          "Mode mismatch in log")
                timing=line("session_setup_s")
                values.append(float(timing["session_transport_s"]))
                # Synchronous writes (in particular the last segment)
                # are included in submission time but lack this timer.
                if "session_write_s=" in log:
                    totals["async_write_s"]+=float(line("session_write_s")["session_write_s"])
                    totals["async_write_count"]+=1
                if "session_gap_s=" in log:
                    totals["gap_s"]+=float(line("session_gap_s")["session_gap_s"])
                    totals["gap_count"]+=1
                v=line("ct_vram_total")
                free.append(int(v["ct_board_free"]))
                check(int(v["ct_vram_total"])>=max(free),"Invalid memory receipt")
                totals["board_bytes"]=int(v["ct_vram_total"])
                totals["active_steps"]+=int(line("bulk_steps")["bulk_steps"])
                for r in sj.rows(z,"dispatch.csv"):
                    check(r["processed"]==r["submitted"] and r["enabled"]=="1","Incomplete reaction")
                    reactions[r["action"]]+=int(r["processed"])
                    discrete.update((r["action"]+" "+r["processed"]+"\n").encode())
                for name in ("series.csv","gamma-actions.csv","conversion-actions.csv","compton-actions.csv"):
                    discrete.update(z.read(name))
                if "pool-blocks.csv" in z.namelist():
                    owners=sj.rows(z,"pool-blocks.csv")
                    check(len(owners)==2 and int(owners[0]["last"])>int(owners[1]["first"]),
                          "Pool did not overlap")
                    totals["overlap_rounds"]+=int(owners[0]["last"])-int(owners[1]["first"])+1
                    for row in owners:
                        check(int(row["primaries"])==514800 and row["born"]==row["children"],
                              "Unbalanced owner counts")
                        totals["secondaries"]+=int(row["born"])
                if "ct_flight_cache=" in log:
                    cache=line("ct_flight_cache")
                    for key in ("cache_hits","cache_refreshes"):totals[key]+=int(cache[key])
                if "same_medium_steps=" in log:
                    walk=line("same_medium_steps")
                    for key in ("same_medium_steps","runs"):totals[key]+=int(walk[key])
                if "hybrid_soft=" in log:
                    hybrid=line("hybrid_soft")
                    for key in ("hybrid_soft","soft_hits"):totals[key]+=int(hybrid[key])
                if "wood_real=" in log:
                    wood=line("flight_mode")
                    for key in ("wood_real","wood_null","wood_exit"):totals[key]+=int(wood[key])
    check(len(set(seeds))==len(seeds),"Repeated seed")
    if free:
        totals["min_observed_free_bytes"]=min(free)
        totals["sampled_board_used_bytes"]=totals["board_bytes"]-min(free)
        check(len(reactions)==8,"Missing reaction type")
    return dict(seeds=seeds,source_sha256=sources.hexdigest(),totals=dict(totals),
                discrete_sha256=discrete.hexdigest() if free else None,reactions=dict(reactions),
                transport_s=math.fsum(values),per_seed_s=values)


def trial(root,name,packets):
    folder=path(root,name,packets)
    marker=st.read(root/"queue-phantom.json")
    cfg=st.read(folder/"request.json")
    arm="cpu" if name=="cpu" else "gpu"
    expected=dict(marker["config"],packets=packets,engine=arm)
    if name=="major":expected["flight"]="woodcock"
    if name in st.CT_ACCELERATION and st.session_flight(name)!="standard":
        expected["flight"]=st.session_flight(name)
    check(cfg==expected and st.segment_plan(cfg)==[100]*(packets//100),"Unexpected study input")
    ctx=study_regions.Context(root/"cases",cfg)
    check(ctx.spec["full"] and ctx.spec["native"] and ctx.saved_count==ctx.n and
          st.sha(ctx.case/"case.json")==marker["case_sha"],"Wrong CT grid")
    # Replay the original immutable ledger, including input, geometry,
    # energy balance, voxel scores, block signals, source hashes and stops.
    result=records.verify(folder,root/"cases")
    n=packets//100
    check(result["status"]["packets"]==packets,"Unexpected endpoint")
    entries=st.read(folder/arm/sj.LEDGER)["entries"]
    info=inspect_proofs(folder,arm,name,entries)
    elapsed=st.read(folder/longjob.HEAD)["seconds"]
    check(len(entries)==len(elapsed)==n,"Unexpected segment count")
    info.update(mode=name,photons=sum(r["photons"] for r in entries),packets=packets,
                case_sha256=marker["case_sha"],blocks=n*2,submission_s=math.fsum(elapsed),
                warm_photons_s=(n-1)*1029600/math.fsum(elapsed[1:]),
                scoring_grid_shape=ctx.shape,scoring_grid_mm=ctx.spec["spacing_mm"])
    data=np.memmap(folder/arm/sj.SIGNALS,dtype="<f8",mode="r",shape=(n,2,len(ctx.regions)))
    grid=np.memmap(folder/arm/sj.BLOCKS,dtype="<f8",mode="r",shape=(n,2,ctx.n))
    check(grid.nbytes==(folder/arm/sj.BLOCKS).stat().st_size,"Bad block size")
    signals={}
    for r in ctx.regions:
        m=r.meta
        if m["role"]=="target_union":key="GTV"
        elif m["role"]=="group" and m["owner"] is None:key=m["kind"]
        elif m["role"]=="site":
            key=m["kind"]+"/"+str(m["a"])+(("-"+str(m["b"])) if m["b"] is not None else "")
        else:continue
        check(m["grams"]>0 and m["state"]=="full","Incomplete ROI")
        signals[key]=np.mean(data[:,:,m["index"]],axis=1)*sm.factor(cfg)/m["grams"]
    check(len(signals)==170,"Missing sites")
    # Interface voxels include both sides of a change in native material ID.
    labels=np.fromfile(ctx.case/"ct-material.u8",dtype="u1").reshape(ctx.shape)
    edge=material_interfaces(labels).ravel()
    total=np.array([e["total_mev"] for e in entries])*.5
    interface=np.array([.5*(row[0,edge].sum()+row[1,edge].sum()) for row in grid])
    signals["interface"]=interface*sm.factor(cfg)/ctx.grams[edge].sum()
    signals["interior"]=(total-interface)*sm.factor(cfg)/ctx.grams[~edge].sum()
    signals["deposited_MeV_block"]=total
    info["regions"]={k:estimate(v) for k,v in signals.items()}
    return info,signals,grid


def compare(left,right,exact=False):
    a,x,g=left
    b,y,h=right
    for key in ("seeds","source_sha256","case_sha256","blocks","packets","photons",
                "scoring_grid_mm","scoring_grid_shape"):
        check(a[key]==b[key],f"Unmatched {key}")
    check(a["totals"]["incident_keV"]==b["totals"]["incident_keV"],"Energy input mismatch")
    result=dict(reference=a["mode"],candidate=b["mode"],
                transport_speedup=a["transport_s"]/b["transport_s"],
                submission_speedup=a["submission_s"]/b["submission_s"],
                regions={k:paired(x[k],y[k]) for k in x})
    if not exact:result["screen"]=site_summary(result["regions"],len(a["seeds"]),x,y)
    if a["mode"]=="cpu" and len(a["seeds"])>=3:
        result["primary"]=primary_checks(x,y)
    if exact:
        check(a["discrete_sha256"]==b["discrete_sha256"] and a["totals"]["hits"]==b["totals"]["hits"],
              "Fixed stream changed transport")
    if exact or (a["mode"],b["mode"])==("combined","walk"):
        peak=0.
        outside=0
        absolute=0.
        check(g.shape==h.shape,"Incompatible voxel arrays")
        for l,r in zip(g,h,strict=True):
            err=np.abs(l-r)
            check(np.isfinite(err).all(),"Invalid energy")
            outside+=int(np.count_nonzero(err>1e-14+2e-12*np.abs(l)))
            absolute+=float(err.sum())
            peak=max(peak,float(err.max()))
        check(not exact or not outside,"Changed fixed-stream dose")
        result.update(max_abs_MeV=peak,checked_voxels=g.size,outside_fixed_tolerance=outside,
                      sum_abs_MeV=absolute)
    return result


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("arms",nargs="+",choices=("baseline","cpu",*st.LARGE_TRIALS,*st.CT_ACCELERATION))
    p.add_argument("--packets",type=int,default=9800,choices=(200,9800))
    args=p.parse_args()
    runs={}
    for name in args.arms:
        runs[name]=trial(args.root.resolve(),name,args.packets)
        info=runs[name][0]
        print(name,info["photons"],info["submission_s"],info["transport_s"],flush=True)
    pairs=[]
    for ref in ("baseline","cpu"):
        if ref not in runs:continue
        for name in runs:
            if name not in (ref,"cpu"):
                pairs.append(compare(runs[ref],runs[name],ref=="baseline" and name=="fixed"))
    if "combined" in runs:
        for name in ("walk","major"):
            if name in runs:pairs.append(compare(runs["combined"],runs[name]))
    if "fast-hybrid" in runs:
        for ref in ("fast","fast-major","fast-walk","combined","major","walk"):
            if ref in runs:pairs.append(compare(runs[ref],runs["fast-hybrid"]))
    with args.output.open("x",encoding="utf8",newline="\n") as f:
        json.dump(dict(arms=[x[0] for x in runs.values()],pairs=pairs),f,indent=2,
                  allow_nan=False,ensure_ascii=False)
        f.write("\n")
