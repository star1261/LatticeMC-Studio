"""Validate paired synthetic CT runs and separate diagnosis from untraced speed."""
from collections import defaultdict
import hashlib
import json
import math
from pathlib import Path
import re
import statistics
import sys

import numpy as np

from queue_profile import check, profile, rows, REACTIONS
from queue_bench import MODES, MARKER

EXACT=("packet-hashes.csv","incident.csv","series.csv","gamma-actions.csv",
       "compton-actions.csv","conversion-actions.csv","dispatch.csv","gamma-nodes.csv",
       "dose-grid.json","ct-geometry.json","centers.txt","ct-material.u8","ct-target.bits",
       "spectrum.csv","photon-sequence.csv")

def check_part(folder,record,*,flight=None):
    text=(folder/"run.log").read_text(errors="replace")
    audit=record["kind"]=="audit"
    trace=record["kind"]=="trace"
    check((folder/"cuda-trace.csv").exists()==trace and
          ("libcupti.so" in (folder/"libraries.log").read_text())==trace and
          (folder/"slot-audit.u64").exists()==audit,"Unexpected timing instrumentation")
    expected="woodcock" if flight and flight.woodcock else "standard"
    if flight and flight.policy in ("hybrid","hybrid_check"):expected="hybrid"
    check(f"photons={record['photons']} " in text and f"source_seed={record['seed']} " in text
          and f"flight_mode={expected}" in text,"Missing launch receipt")
    mode=record["mode"] if not flight else "baseline"
    check(mode in MODES,"Unknown queue mode")
    check(("ct_queue_policy=" not in text if mode=="baseline" else
           f"ct_queue_policy={mode} " in text),"Policy mismatch")
    times=re.findall(r"session_transport_s=([0-9.eE+-]+)",text)
    check(len(times)==1 and float(times[0])==record["transport_s"]
          and 0<record["transport_s"]<=record["wall_s"]<math.inf,"Bad timing record")
    series=rows(folder/"series.csv")
    steps=sum(int(r["iterations"]) for r in series)
    check(sum(int(r["generated"]) for r in series)==record["photons"] and
          all(r["iterations"]==r["scored"] and r["failed"]==r["cuts"]=="0" for r in series),
          "Incomplete transport")
    dispatch=rows(folder/"dispatch.csv")
    check([r["action"] for r in dispatch]==[name for _,name in REACTIONS]
          and all(int(r["steps"])==steps and r["enabled"]=="1" and
                  r["submitted"]==r["processed"] for r in dispatch),"Reaction count mismatch")
    gamma=rows(folder/"gamma-actions.csv")
    for idx,key in ((3,"phot"),(4,"compt"),(5,"conv"),(6,"rayl")):
        check(sum(int(r[key]) for r in gamma)==int(dispatch[idx]["processed"]),
              "Mismatched photon reaction "+key)
    if audit:
        slots=np.fromfile(folder/"slot-audit.u64",dtype="<u8").reshape(record.get("slots",65536),4)
        check(int(slots[:,0].sum())==sum(int(r["active"]) for r in series),"Wrong slot count")
    if trace:
        result=profile(folder)
        for idx,row in enumerate(dispatch):
            expected=(128 if idx in (0,4) else 64,128)
            if mode in ("sparse","compact") and idx!=4:
                expected=(2,128)
            if mode=="compact" and idx==4:
                expected=(8,128)
            if (mode=="photo" and idx==3) or (mode=="separate" and idx!=4):
                expected=(32,1)
            actual=result["categories"]["reaction/"+row["action"]]["grid"]
            check(actual==expected,"Unexpected launch geometry for "+row["action"])
        return result


def compare(reference,other,audit,*,history=False):
    exact=list(EXACT)
    if history:
        # With slot-independent streams the transport graph may drain once
        # or twice. Its steps and warp statistics are not physics counts.
        exact.remove("series.csv")
        exact.remove("dispatch.csv")
        for a,b in zip(rows(reference/"dispatch.csv"),rows(other/"dispatch.csv"),strict=True):
            for key in ("action","processed","submitted"):
                check(a[key]==b[key],"Changed reaction count")
    if audit:
        exact.append("slot-audit.u64")
    if (reference/"dispatch-lengths.csv").is_file() or (other/"dispatch-lengths.csv").is_file():
        exact.append("dispatch-lengths.csv")
    for name in exact:
        check((reference/name).read_bytes()==(other/name).read_bytes(),"Mismatch: "+name)
    for name in ("batches.csv","urban-actions.csv"):
        for a,b in zip(rows(reference/name),rows(other/name),strict=True):
            check(a.keys()==b.keys(),"Changed columns")
            for key in a:
                if key.endswith("_MeV") or key in ("other","target","within","between"):
                    check(math.isfinite(float(a[key])) and math.isfinite(float(b[key]))
                          and math.isclose(float(a[key]),float(b[key]),rel_tol=2e-12,abs_tol=1e-14),
                          f"Energy mismatch {name} {key}")
                else:
                    check(a[key]==b[key],f"Count mismatch {name} {key}")
    grid=json.loads((reference/"dose-grid.json").read_bytes())
    # Each scoring block also stores the unscored energy outside the mesh.
    n=math.prod(grid["shape"])
    expected=(n+1)*len(rows(reference/("batches.csv" if history else "series.csv")))
    check(n>0 and expected>0,"Empty mesh")
    x,y=[np.memmap(p/"scored-blocks.f64",dtype="<f8",mode="r") for p in (reference,other)]
    check(x.size==y.size==expected,"Missing grid elements")
    peak=0.
    for i in range(0,x.size,1<<20):
        a,b=x[i:i+(1<<20)],y[i:i+(1<<20)]
        check(np.isfinite(a).all() and np.isfinite(b).all(),"Non-finite energy")
        np.testing.assert_allclose(b,a,rtol=2e-12,atol=1e-14)
        peak=max(peak,float(np.max(np.abs(a-b))))
    return peak


def analyze(root):
    groups=defaultdict(dict)
    fixture=json.loads((root/MARKER).read_bytes())
    for receipt in sorted((root/"results").glob("*/trial.json")):
        r=json.loads(receipt.read_bytes())
        check("study" not in r,"Wrong study for queue analysis")
        check(fixture["case_sha"]==r["case"],"Case mismatch")
        key=(r["case"],r["binary"],r["kind"],r["seed"])
        check(r["mode"] not in groups[key],"Duplicate sample, use fresh seeds")
        folder=(root/r["path"]).resolve()
        check(folder.is_relative_to(receipt.parent.resolve()) and folder.name=="gpu","Invalid trial path")
        groups[key][r["mode"]]=(r,folder)
    check(groups,"Missing trials")
    out=[]
    paired=defaultdict(list)
    policies={}
    audited={}
    for (case,binary,kind,seed),items in groups.items():
        check(kind in ("audit","time","trace") and "baseline" in items,"Missing paired control")
        check(len(items)>1 and policies.setdefault((case,binary,kind),set(items))==set(items),
              "Incomplete or unbalanced trial group")
        base,reference=items["baseline"]
        for name,(record,folder) in items.items():
            diag=check_part(folder,record)
            item={k:v for k,v in record.items() if k!="path"}
            item["order"]=list(items).index(name)+1
            if diag:
                item["profile"]=diag
            if kind=="audit":
                digest=hashlib.sha256((folder/"slot-audit.u64").read_bytes()).hexdigest()
                check(audited.setdefault((case,seed),digest)==digest,"Slot audit changed across builds")
                item["slot_digest"]=digest
            if name!="baseline":
                item["max_abs_MeV"]=compare(reference,folder,kind=="audit")
                if kind=="time":
                    paired[case,binary,name].append((base,record))
            out.append(item)
    summary=[]
    for (case,binary,mode),pairs in paired.items():
        rec=dict(case=case,binary=binary,mode=mode,seeds=[a["seed"] for a,b in pairs])
        for k in ("transport_s","wall_s"):
            ratios=[a[k]/b[k] for a,b in pairs]
            rec[k]=dict(baseline=statistics.mean(a[k] for a,b in pairs),
                        candidate=statistics.mean(b[k] for a,b in pairs),
                        paired_speedup=statistics.geometric_mean(ratios),
                        wins=sum(r>1 for r in ratios))
        summary.append(rec)
    return dict(trials=out,comparisons=summary)


if __name__=="__main__":
    result=analyze(Path(sys.argv[1]).resolve())
    if len(sys.argv)>2:
        with Path(sys.argv[2]).open("x",encoding="utf8",newline="\n") as f:
            json.dump(result,f,indent=2,allow_nan=False)
            f.write("\n")
    print("Verified",len(result["trials"]),"trials")
    for rec in result["comparisons"]:
        print(rec["mode"],len(rec["seeds"]),"pairs",rec["transport_s"],rec["wall_s"])
