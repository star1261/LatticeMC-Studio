"""Read single-field CUPTI records. Timing comparisons must use untraced trials."""
import csv
from collections import Counter
import json
from pathlib import Path
import sys


# Celeritas 0.7.1 / CUDA 12.9 Itanium symbols. Match names, never numeric
# symbol IDs (assigned by asynchronous callbacks). Keep fused work together.
REACTIONS=(
    ("MollerBhabhaExecutor","ioni-moller-bhabha"),
    ("SeltzerBergerExecutor","brems-sb"),
    ("RelativisticBremExecutor","brems-rel"),
    ("LivermorePEExecutor","photoel-livermore"),
    ("lattice_gamma3gpu7Scatter","g4-compton-scatter"),
    ("lattice_gamma3gpu10Conversion","g4-pair-conversion"),
    ("RayleighExecutor","scat-rayleigh"),
    ("EPlusGGExecutor","annihil-2-gamma"),
)
CATEGORIES=(
    ("sample_queue_lengths","queue_probe"),
    ("PhotonStepILb1","photon_flight"),("PhotonStepILb0","photon_choice"),
    ("AlongStepNeutral","neutral_propagation"),("BoundaryAction","boundary"),
    ("PropagationApplier","charged_propagation"),("lattice_lanes","charged_step"),
    ("StepGather","scoring_gather"),("tally_independent","scoring_grid"),
    ("Deferred","pre_step"),("index_actions","queue_index"),
    ("DiscreteSelect","discrete_select"),("TrackingCut","tracking_cut"),
)


def check(ok,why):
    if not ok:
        raise ValueError(why)


def rows(path,sep=","):
    with path.open(encoding="utf8",newline="") as stream:
        return list(csv.DictReader(stream,delimiter=sep))


def category(name):
    if "lattice_queue" in name and "process" in name:
        tags=[label for token,label in REACTIONS if token in name]
        check(len(tags)==1,"Unknown reaction executor")
        return "reaction/"+tags[0]
    for token,label in CATEGORIES:
        if token in name:
            return label
    return "slot_management_and_other"


def queue_trace(folder,iterations):
    lengths=rows(folder/"dispatch-lengths.csv")
    check(len(lengths)==iterations and all(int(row["step"])==i
          for i,row in enumerate(lengths,1)),"Broken queue step sequence")
    summary=rows(folder/"dispatch.csv")
    check([r["action"] for r in summary]==[tag for _,tag in REACTIONS],"Unknown queue order")
    result={}
    for row in summary:
        label=row["action"]
        counts=[int(r[label]) for r in lengths]
        check(min(counts)>=0 and max(counts)==int(row["peak"])<=int(row["capacity"])
              and len(counts)-counts.count(0)==int(row["nonempty"])
              and sum(counts)==int(row["submitted"])==int(row["processed"]),
              "Inconsistent per-step counts for "+label)
        result["reaction/"+label]=counts
    return result


def profile(folder):
    note,=rows(folder/"cuda-trace.csv")
    check([int(note[k]) for k in ("api","lost","errors")]==[28,0,0],"Incomplete capture")
    names={int(r["id"]):r["kernel"] for r in rows(folder/"cuda-symbols.tsv","\t")}
    check(set(names)==set(range(int(note["symbols"]))),"Unexpected symbol table")
    groups={i:category(v) for i,v in names.items()}
    series=rows(folder/"series.csv")
    iterations=sum(int(r["iterations"]) for r in series)
    resident,=rows(folder/"resident.csv")
    check(iterations==int(resident["graph_iterations"])==int(resident["score_launches"])>0,
          "Step count mismatch")
    sampled="queue_probe" in groups.values()
    check(sampled==(folder/"dispatch-lengths.csv").is_file(),"Missing or unexpected queue sample")
    counts=queue_trace(folder,iterations) if sampled else {}
    empty_calls,empty_ns=Counter(),Counter()
    sizes={}
    duration=Counter()
    calls=Counter()
    previous=count=step=batch=0
    signature=[]
    expected=None
    state="outside"
    context=None
    streams={}
    with (folder/"cuda-events.csv").open(encoding="utf8",newline="") as f:
        for event in csv.DictReader(f):
            count+=1
            i=int(event["kernel"])
            start,end=int(event["start_ns"]),int(event["end_ns"])
            check(i in names and 0<start<end and start>=previous,"Broken record")
            previous=start
            name=names[i]
            if "open_batch" in name:
                check(state=="outside" and batch<len(series),"Unexpected batch start")
                state="setup"
            if state=="outside":
                continue
            # CUDA may schedule the nested WHILE body on a dedicated stream.
            identity=tuple(event[k] for k in ("device","context","graph"))
            if context is None:
                context=identity
            check(identity==context and int(event["node"])>0 and
                  streams.setdefault(state,event["stream"])==event["stream"],
                  "Unexpected graph or stream")
            if "verify_primaries" in name:
                check(state=="setup","Unexpected primary gate")
                state="step"
                continue
            if "close_batch" in name:
                check(state=="end" and not signature,"Incomplete batch")
                batch+=1
                state="outside"
                step=0
                continue
            if state!="step":
                continue
            group=groups[i]
            size=(int(event["blocks"]),int(event["threads"]))
            check(min(size)>0,"Invalid launch size")
            if group.startswith("reaction/"):
                check(sizes.setdefault(group,size)==size,"Changed queue geometry")
                if sampled:
                    idx=calls[group]
                    check(idx==calls["queue_probe"]-1 and idx<iterations,
                          "Queue sample out of order")
                    if not counts[group][idx]:
                        empty_calls[group]+=1
                        empty_ns[group]+=end-start
            duration[group]+=end-start
            calls[group]+=1
            signature.append((i,event["node"],size))
            if "decide" in name:
                if expected is None:
                    expected=signature
                check(signature==expected and len(signature)==int(resident["graph_nodes"]),
                      "Incomplete iteration or different kernel order")
                signature=[]
                step+=1
                if step==int(series[batch]["iterations"]):
                    state="end"
    check(count==int(note["kernels"]) and state=="outside" and batch==len(series),"Partial graph trace")
    for label in ["queue_index","photon_flight","photon_choice","boundary","scoring_grid",
                  *("reaction/"+tag for _,tag in REACTIONS)]:
        check(calls[label]==iterations,f"Missing {label} records")
    if sampled:
        check(calls["queue_probe"]==iterations,"Incomplete queue samples")
        probe_ms=duration.pop("queue_probe")/1e6
    total=sum(duration.values())
    return dict(records=count,iterations=iterations,step_kernel_ms=total/1e6,
                **(dict(probe_ms=probe_ms,empty_calls=sum(empty_calls.values()),
                        empty_ms=sum(empty_ns.values())/1e6) if sampled else {}),
                categories={k:dict(ms=ns/1e6,pct=ns*100/total,calls=calls[k],
                                   **(dict(empty_calls=empty_calls[k],empty_ms=empty_ns[k]/1e6)
                                      if k in counts else {}),
                                   **(dict(grid=sizes[k]) if k in sizes else {}))
                            for k,ns in duration.most_common()})


if __name__=="__main__":
    print(json.dumps(profile(Path(sys.argv[1])),indent=2))
