"""Validate native CT photon optimisation experiments using only synthetic files."""
import argparse
from collections import defaultdict
import json
import math
from pathlib import Path
import re
import statistics

import numpy as np
from flight_bench import MODES, schedule
from queue_bench import MARKER
from queue_results import check, check_part, compare, rows
from study_regions import Context
import settings as st


def numbers(log,pattern):
    result=re.findall("^"+pattern+"$",log,re.M)
    check(len(result)==1,"Missing or duplicated evidence: "+pattern)
    return tuple(map(int,result[0]))


def metrics(log,mode):
    opt=MODES[mode]
    steps,choices=numbers(log,r"gamma_port_steps=(\d+) gamma_port_choices=(\d+) invalid=0")
    item=dict(steps=steps,choices=choices)
    names=re.findall(r"^ct_flight_test=(\w+) bytes=[1-9]\d*$",log,re.M)
    check(names==([opt.policy] if opt.policy else []),"Wrong experimental kernel")
    check(steps>0 and 0<choices<=steps and log.count("ct_flight_test=")==len(names),
          "Invalid photon statistics")
    check("walk_error=" not in log,"Invalid navigation")
    hybrid=mode.startswith("hybrid")
    check(("same_medium_steps=" in log)==(mode.startswith("walk") or hybrid),"Unexpected geometry path")
    check(("hybrid_soft=" in log)==hybrid,"Unexpected soft path")
    check(("wood_real=" in log)==opt.woodcock,"Unexpected Woodcock path")
    check(("ct_flight_cache=" in log)==bool(opt.cache),"Unexpected cache setting")
    if opt.cache:
        cache,h,r=numbers(log,r"ct_flight_cache=(\d+) cache_hits=(\d+) cache_refreshes=(\d+)")
        check(cache==opt.cache and h>0 and r>0 and h+r==steps,"Invalid cache counters")
        item.update(hits=h,refreshes=r)
    if opt.woodcock:
        scheme="hybrid" if hybrid else "woodcock"
        real,exits,nulls=numbers(log,rf"flight_mode={scheme} wood_real=(\d+) wood_exit=(\d+) wood_null=(\d+)")
        check(real>0 and nulls>0 and real+exits<=steps,"Missing Woodcock collisions")
        item.update(real=real,exits=exits,nulls=nulls)
    if hybrid:
        soft,hits=numbers(log,r"hybrid_soft=(\d+) soft_hits=(\d+)")
        check(0<hits<=soft and soft+real+exits<=steps,"Invalid soft path counters")
        item.update(soft=soft,soft_hits=hits)
    if mode.startswith("walk") or hybrid:
        n,runs,interfaces,checked=numbers(log,
              r"same_medium_steps=(\d+) runs=(\d+) interfaces=(\d+) checked=(\d+)")
        verify=mode.endswith("_check")
        if hybrid:check(runs<=soft,"Overlapping flights")
        check(runs>0 and runs<=n<=24*runs and checked==(n if verify else 0)
              and (interfaces>0 if verify else interfaces==0),"Incomplete geometry replay")
        item.update(collapsed=n,runs=runs,checked=checked,interfaces=interfaces)
    return item


def material_interfaces(labels):
    # Both sides of every internal face with different material/density IDs.
    mask=np.zeros_like(labels,dtype=bool)
    for axis in range(3):
        a,b=labels.swapaxes(0,axis),mask.swapaxes(0,axis)
        edge=a[:-1]!=a[1:]
        b[:-1]|=edge
        b[1:]|=edge
    return mask


def regional(ctx,folder,log,interface):
    check(json.loads((folder/"dose-grid.json").read_bytes())==ctx.spec and ctx.spec["full"],
          "Changed scoring extent")
    check(st.sha(folder/"ct-target.bits")==st.sha(ctx.case/"gtv.bits") and
          st.sha(folder/"ct-material.u8")==st.sha(ctx.case/"ct-material.u8"),"Changed phantom")
    expected=[float(b["other"]) for b in rows(folder/"batches.csv")]
    raw=np.memmap(folder/"scored-blocks.f64",mode="r",dtype="<f8")
    check(len(expected)==2 and raw.size==2*(ctx.n+1),"Missing scoring block")
    blocks=raw.reshape(2,ctx.n+1)
    check(np.isfinite(raw).all() and raw.min()>=0 and not np.any(blocks[:,-1]),
          "Negative, nonfinite or unscored energy")
    np.testing.assert_allclose(blocks.sum(axis=1),expected,rtol=1.e-8,atol=1.e-12)
    scored,=re.findall(r" scored_MeV=([\d.eE+-]+) unscored_MeV=0\b",log)
    check(math.isclose(float(scored),sum(expected),rel_tol=1e-8),"Inconsistent energy ledger")
    incident,=re.findall(r" input_kev=(\d+) ",log)
    spectrum=rows(folder/"incident.csv")
    check(sum(int(r["energy_kev"])*int(r["photons"]) for r in spectrum)==int(incident)
          and sum(int(r["photons"]) for r in spectrum)==100*st.photons_per_packet(ctx.cfg["points"]),
          "Inconsistent primary energy")
    deposited,=re.findall(r" launches=\d+ MeV=([\d.eE+-]+) ",log)
    check(0<sum(expected)<int(incident)/1000. and
          math.isclose(float(deposited),sum(expected),rel_tol=1.e-8),"Unexpected deposited energy")
    # Same masses and number of primaries for both arms, so ratios of energy
    # per gram are also ratios of mean absorbed dose per incident photon.
    energy=np.sum(blocks[:,:-1],axis=0)
    values=ctx.values(energy)
    reduced=dict(deposited_MeV=sum(expected))
    sites={}
    for region,value in zip(ctx.regions,values,strict=True):
        info=region.meta
        if info["role"]=="site":
            check(info["grams"]>0 and info["state"]=="full","Incomplete site")
            loc=(str(info["a"]) if info["b"] is None else f"{info['a']}-{info['b']}")
            sites[info["kind"]+"/"+loc]=float(value)/info["grams"]
            continue
        elif info["role"]=="target_union":
            name="GTV"
        elif info["role"]=="group" and info.get("owner") is None:
            name=info["kind"]
        else:
            continue
        check(info["grams"]>0 and value>0,"Empty test region")
        reduced[name+"_MeV_g"]=float(value)/info["grams"]
    check(len(reduced)==6 and len(sites)==165,"Missing regional comparison")
    for key,mask in (("interface",interface),("interior",~interface)):
        reduced[key+"_MeV_g"]=float(energy[mask].sum()/ctx.grams[mask].sum())
    return reduced,sites,int(incident)


def differences(pairs,key):
    result={}
    for k in pairs[0][0][key]:
        base=statistics.mean(a[key][k] for a,b in pairs)
        check(base>0,"No reference energy at "+k)
        diff=[b[key][k]-a[key][k] for a,b in pairs]
        result[k]=dict(mean_change_pct=100*statistics.mean(diff)/base,
                       paired_se_pct=100*statistics.stdev(diff)/math.sqrt(len(pairs))/base)
        if key=="sites":
            result[k]["per_seed_change_pct"]=[round(100*x/base,6) for x in diff]
    return result


def summarize(pairs):
    data=dict(seeds=[a["seed"] for a,b in pairs])
    for key in ("transport_s","wall_s"):
        ratios=[a[key]/b[key] for a,b in pairs]
        data[key]=dict(control=statistics.mean(a[key] for a,b in pairs),
                       trial=statistics.mean(b[key] for a,b in pairs),
                       paired_speedup=statistics.geometric_mean(ratios),
                       wins=sum(x>1. for x in ratios))
    if len(pairs)>1:
        data["regional"]=differences(pairs,"regions")
        if pairs[0][1].get("mode")=="walk":
            data["sites"]=differences(pairs,"sites")
    return data

def verify_schedule(trials):
    expected=[(kind,seed,name,position)
              for kind,seed,modes in schedule() for position,name in enumerate(modes,1)]
    actual=[(r["kind"],r["seed"],r["mode"],r["order"]) for r in trials]
    check(actual==expected,"Incomplete or reordered study")
    check(len({r["binary"] for r in trials})==1,"Mixed executables")


def analyze(root,*,suite=False):
    marker=json.loads((root/MARKER).read_bytes())
    ctx=Context(root/"cases",marker["config"])
    check(marker["case_sha"]==st.sha(ctx.case/"case.json"),"Wrong synthetic case")
    check(tuple(marker["shape"])==ctx.shape and
          ctx.cfg["scoring"]["grid"]["spacing_mm"]=="native","Expected a native grid")
    labels=np.fromfile(ctx.case/"ct-material.u8",dtype="u1").reshape(ctx.shape)
    interface=material_interfaces(labels).ravel()
    check(interface.any() and not interface.all(),"Missing material interfaces")
    out=[]
    groups=defaultdict(dict)
    for path in sorted((root/"results").glob("*/trial.json")):
        r=json.loads(path.read_bytes())
        mode,kind=r["mode"],r["kind"]
        check(r["study"]=="flight" and r["case"]==marker["case_sha"]
              and mode in MODES and kind in {"time","audit"},"Wrong study or case")
        check(r["photons"]==st.photons_per_packet(ctx.cfg["points"])*100,"Wrong workload")
        if kind=="time":
            check(mode!="verify" and not mode.endswith("_check"),"Never time a diagnostic arm")
        folder=(root/r.pop("path")).resolve()
        check(folder.is_relative_to(path.parent.resolve()) and folder.name=="gpu","Invalid path")
        batch=groups[r["binary"],kind,r["seed"]]
        check(mode not in batch,"Repeated mode for the same seed")
        check_part(folder,r,flight=MODES[mode])
        text=(folder/"run.log").read_text(errors="replace")
        r["counters"]=metrics(text,mode)
        check(sum(int(line["ported_steps"]) for line in rows(folder/"gamma-actions.csv"))==
              r["counters"]["steps"],"Wrong number of photon steps")
        r["regions"],r["sites"],r["input_keV"]=regional(ctx,folder,text,interface)
        if kind=="audit":
            r["slot_digest"]=st.sha(folder/"slot-audit.u64")
        r["order"]=len(batch)+1
        batch[mode]=r,folder
        out.append(r)
    check(groups,"Missing results")
    if suite:
        verify_schedule(out)
        check(len(list((root/"results").iterdir()))==len(out),"Incomplete submission")
    compare_sets=defaultdict(list)
    for (binary,kind,seed),batch in groups.items():
        for name,(r,folder) in batch.items():
            baseline="woodcock" if MODES[name].woodcock else "baseline"
            check(baseline in batch and len(batch)>1,"Unpaired trial")
            control,ref=batch[baseline]
            if name in ("walk","walk_check"):
                # Removing a boundary changes slot refill order. The normal
                # arm remains a statistical reference, with identical primaries.
                for f in ("packet-hashes.csv","incident.csv","spectrum.csv","gamma-nodes.csv"):
                    check(st.sha(ref/f)==st.sha(folder/f),"Unexpected input difference")
                if name=="walk_check":
                    check("walk" in batch,"No control for the navigation replay")
                    r["max_abs_MeV"]=compare(batch["walk"][1],folder,kind=="audit")
                    check(r["counters"]["collapsed"]==batch["walk"][0]["counters"]["collapsed"],
                          "Different homogeneous paths")
            elif name!=baseline:
                r["max_abs_MeV"]=compare(ref,folder,kind=="audit")
                if MODES[name].woodcock:
                    check(r["counters"]==control["counters"],"Woodcock history changed")
                if MODES[name].cache and "reuse" in batch:
                    check(r["counters"]==batch["reuse"][0]["counters"],"Different cache usage")
            if kind=="time" and name!=baseline:
                compare_sets[binary,baseline,name].append((control,r))
        if kind=="time" and "reuse" in batch and "packed" in batch:
            compare_sets[binary,"reuse","packed"].append((batch["reuse"][0],batch["packed"][0]))
    result=[]
    for (binary,baseline,mode),pairs in compare_sets.items():
        result.append(dict(binary=binary,baseline=baseline,mode=mode,**summarize(pairs)))
    for row in out:
        del row["sites"]
    return dict(trials=out,comparisons=result)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("output",type=Path,nargs="?")
    parser.add_argument("--suite",action="store_true")
    args=parser.parse_args()
    report=analyze(args.root.resolve(),suite=args.suite)
    print("Verified",len(report["trials"]),"trials")
    for x in report["comparisons"]:
        print(x["baseline"],x["mode"],len(x["seeds"]),x["transport_s"])
    if args.output:
        with args.output.open("x",encoding="utf8",newline="\n") as stream:
            json.dump(report,stream,indent=2,allow_nan=False)
            stream.write("\n")
