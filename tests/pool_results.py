"""Validate pool runs and separate uninstrumented timings from diagnostic probes."""
from collections import defaultdict
import argparse
import json
from pathlib import Path

import numpy as np

from pool_bench import MODES,schedule
from queue_bench import MARKER
from queue_results import check, rows, compare, check_part
from flight_results import regional, material_interfaces, differences, summarize, Context
import settings as st
import measure


def tail(series, samples, slots):
    cursor=under=ns=offpeak=active=0
    events=[]
    for i,s in enumerate(series):
        part=samples[cursor:cursor+int(s["iterations"])]
        total=0
        for j,r in enumerate(part,1):
            a,t=int(r["active"]),int(r["ns"])
            check(int(r["event"])==i and int(r["step"])==j and int(r["slots"])==slots
                  and 0<a<=slots and t>0,"Incomplete trace")
            total+=a
            ns+=t
            if a<slots:offpeak+=t
            if a<slots/2:under+=t
        check(total==int(s["active"]) and part[-1]["alive"]==part[-1]["queued"]=="0",
              "Active count or drain mismatch")
        active+=total
        cursor+=len(part)
        events.append(dict(steps=len(part),last_active=int(part[-1]["active"]),
                           last10=[int(x["active"]) for x in part[-10:]]))
    check(cursor==len(samples),"Unexpected trace rows")
    return dict(events=events,steps=cursor,step_ns=ns,slot_fill=active/(slots*cursor),
                under_half_fraction=under/ns,below_full_fraction=offpeak/ns)


def validate(folder,r):
    mode=MODES[r["mode"]]
    check((r["slots"],r["width"],r["history"])==tuple(mode[:3]),"Invalid experiment flags")
    check_part(folder,dict(r,mode="baseline"))
    text=(folder/"run.log").read_text(errors="replace")
    check((folder/"track-steps.csv").exists()==(r["kind"]=="profile"),"Wrong profiling mode")
    check(int(measure.line_values(text,"charge_path=")["charge_path"])==mode.charge,
          "Wrong charged scheduling")
    spec=measure.line_values(text,"mode=")
    check(int(spec["slots"])==r["slots"] and int(spec["transport_seed"])==st.seed2(r["seed"]),
          "Wrong slot count or seed")
    measure.check_device(folder,text,spec,r["photons"],2)
    series=rows(folder/"series.csv")
    r["steps"]=sum(int(x["iterations"]) for x in series)
    r["active"]=int(series[-1]["cumulative_steps"])
    r["reactions"]=[int(x["processed"]) for x in rows(folder/"dispatch.csv")]
    if r["kind"]=="profile":
        r["tail"]=tail(series,rows(folder/"track-steps.csv"),r["slots"])
    if r["kind"]=="audit":
        slots=np.fromfile(folder/"slot-audit.u64",dtype="<u8").reshape(r["slots"],4)
        r["secondaries"]=int(slots[:,1].sum())
    check((folder/"pool-blocks.csv").exists()==(mode.width>1 or mode.history),"Wrong pool receipt")
    if mode.width>1 or mode.history:
        data=[{k:int(v) for k,v in x.items()} for x in rows(folder/"pool-blocks.csv")]
        check(all(x["history"]==mode.history and x["width"]==mode.width for x in data),
              "Wrong random stream")
        check(sum(x["electrons"]+x["positrons"] for x in data)==
              int(measure.line_values(text,"charge_path=")["selected"]),"Lost charged particles")
        if r["kind"]=="audit":
            check(sum(x["born"] for x in data)==r["secondaries"],"Slot and owner totals disagree")
        if mode.width>1:
            check(data[0]["last"]>data[1]["first"],"No overlap")
        r["owners"]=data
    return text


def analyze(root,*,suite=False):
    marker=st.read(root/MARKER)
    ctx=Context(root/"cases",marker["config"])
    check(marker["case_sha"]==st.sha(ctx.case/"case.json") and ctx.cfg["case_id"]=="ctsynthetic"
          and tuple(marker["shape"])==ctx.shape and len(ctx.cfg["points"])==33
          and ctx.cfg["scoring"]["grid"]["spacing_mm"]=="native","Wrong synthetic case")
    interface=material_interfaces(np.fromfile(ctx.case/"ct-material.u8",dtype="u1").reshape(ctx.shape)).ravel()
    out=[]
    experiments=defaultdict(dict)
    for path in sorted((root/"results").glob("*/trial.json")):
        r=st.read(path)
        key=r["kind"],r["seed"]
        name=r["mode"]
        check(r["study"]=="pool" and name in MODES and r["kind"] in ("profile","audit","time")
              and r["case"]==marker["case_sha"] and name not in experiments[key] and
              r["photons"]==100*st.photons_per_packet(ctx.cfg["points"]),"Wrong trial")
        folder=(root/r.pop("path")).resolve()
        check(folder.is_relative_to(path.parent.resolve()) and folder.name=="gpu","Invalid directory")
        text=validate(folder,r)
        r["regions"],r["sites"],r["incident_keV"]=regional(ctx,folder,text,interface)
        experiments[key][name]=(r,folder)
        out.append(r)
    check(out and len({r["binary"] for r in out})==1,"Mixed builds")
    if suite:
        check([(r["kind"],r["seed"],r["mode"]) for r in out]==
              [(k,s,m) for k,s,modes in schedule() for m in modes],"Incomplete or reordered suite")
    for trials in experiments.values():
        base=next(iter(trials.values()))[1]
        ref=None
        for r,folder in trials.values():
            for f in ("packet-hashes.csv","incident.csv","spectrum.csv","photon-sequence.csv","gamma-nodes.csv"):
                check(st.sha(base/f)==st.sha(folder/f),"Changed source or physics table")
            if not r["history"]:continue
            if ref is None:
                ref=r,folder
                continue
            before,old=ref
            for a,b in zip(before["owners"],r["owners"],strict=True):
                check(all(a[k]==b[k] for k in ("primaries","born","children","photons","electrons","positrons")),
                      "Block counts changed with slot mapping")
            r["against"]=before["mode"]
            r["max_abs_MeV"]=compare(old,folder,False,history=True)
    comparisons={}
    for a,b in (("baseline","continuous"),("baseline","large"),("history_large","continuous"),
                ("baseline","positron"),("large","positron"),
                ("continuous","positron"),("continuous","joined"),("baseline","pool_history"),
                ("history","pool_history"),("pool_history","continuous")):
        pairs=[(group[a][0],group[b][0]) for (kind,_),group in experiments.items()
               if kind=="time" and a in group and b in group]
        if not pairs:continue
        result=summarize(pairs)
        if a=="baseline" and b=="positron" and len(pairs)>1:
            result["sites"]=differences(pairs,"sites")
        comparisons[a+" vs "+b]=result
    for r in out:del r["sites"]
    return dict(trials=out,comparisons=comparisons)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("--output",type=Path)
    p.add_argument("--suite",action="store_true")
    args=p.parse_args()
    result=analyze(args.root.resolve(),suite=args.suite)
    print("Validated",len(result["trials"]),"trials")
    for key,r in result["comparisons"].items():
        print(key,r["transport_s"],r["wall_s"])
    if args.output:
        with args.output.open("x",encoding="utf8",newline="\n") as f:
            json.dump(result,f,ensure_ascii=False,allow_nan=False,indent=2)
            f.write("\n")
