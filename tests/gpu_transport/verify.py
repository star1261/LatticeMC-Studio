"""Verify the released transport receipts and isolated sampling evidence offline."""
from pathlib import Path
from hashlib import sha256
import json
import math
import statistics
import sys

if not __debug__:raise SystemExit("Run without -O")
HERE=Path(__file__).resolve().parent
DATA=HERE.parents[1]/"docs/实测数据"
sys.path.insert(0,str(HERE.parent/"gpu_pipeline"))
from receipts import review,review_pair

CASES=("GPU输运预热","GPU输运亿级对照","GPU输运峰谷复核","GPU输运诊断","GPU谷区抽样研究")


def load():
    hashes=json.loads((HERE/"receipts.json").read_bytes())
    assert set(hashes)==set(CASES)
    values=[]
    for name in CASES:
        raw=(DATA/(name+".json")).read_bytes()
        assert sha256(raw).hexdigest()==hashes[name],name
        values.append(json.loads(raw))
    return values


def rows(obj):
    keys=obj["columns"]
    assert keys and len(set(keys))==len(keys)
    return [dict(zip(keys,r,strict=True)) for r in obj["rows"]]


def diagnostic(d):
    assert d["schema"]==1 and len(set(d["source_sha256"]))==2
    assert d["restored"]=="ERR_NVGPUCTRPERM" and "unavailable" in d["sanitizer"]
    summary=d["summary"]
    assert set(d["counters"])==set(summary["counter_runs"])=={
        "core2","fine_core1","sparse1","late1","sass1"}
    assert sum(len(rows) for rows in d["counters"].values())==42
    for tag,r in summary["counter_runs"].items():
        assert len(r["sha256"])==64 and len(d["counters"][tag])==r["kernels"]
        assert r["max_MeV"]<=1e-12
    for tag in ("core2","fine_core1"):
        table={r["name"]:r for r in d["counters"][tag]}
        for k in ("MscApplier","ElossApplier"):
            assert float(table[k]["fp64_pipe_pct"])>79 and float(table[k]["dram_pct"])<26
        assert float(table["high"]["inst_threads_per_warp"])<7
    s=d["high_flight"]["sass1"]
    c=s["flow"]
    assert c["inside"]+c["outside"]==c["high"]==21183
    assert c["inside"]==c["terminal_entries"]==4260
    assert c["proposed"]==c["inside"]+c["rejected"]==9530
    assert c["initial_warps"]==662 and c["inside_warps"]==658
    ratio=sum(s["three_op_predicated_threads"].values())/s["totals"]["dadd_dmul_dfma_warps"]
    assert abs(ratio-s["totals"]["three_op_pred_on_per_warp"])<1e-5
    kernels={r["tag"]:r for r in d["trace"]}
    assert len(kernels)==11 and all(float(r["peak_mev"])<=1e-12 for r in kernels.values())
    for prefix in ("","fine_"):
        a,b=(kernels[prefix+k] for k in ("trace_now","trace_mix"))
        assert a["steps"]==b["steps"]
        for k in ("high","sparse"):
            assert 0<float(b[k])<float(a[k])
    assert d["quotient_trials"]==96*(1<<19) and d["cdf_trials"]==1<<21
    guard=d["guard"]
    assert len(guard)==4 and sum(r["guard_tickets"] for r in guard)==28584473
    assert sum(r["guard_lanes"] for r in guard)==10728275
    assert all(r["faults"]==r["fp32_changed"]==0 and r["max_abs_MeV"]<=1e-12 and
               r["canaries"]==128 for r in guard)
    primary=[r for r in d["checkpoint_pairs"] if "sel" in r["tags"][1]]
    assert len(primary)==5
    for pair in primary:
        assert pair["warm_transport_s"][1]<pair["warm_transport_s"][0]
        assert sum(f["photons"] for f in pair["fields"])==pair["photons"]
        for f in pair["fields"]:
            assert f["fp32_changed"]==f["nonzero_mismatch"]==0 and f["max_abs_MeV"]<=1e-12


def handoff(d,release):
    staged=d["initial"]
    review(staged,98,280389173,transport=True)
    assert staged["arms"][0]==release["arms"][0]
    assert staged["wall"][0]==release["wall"][0]
    assert staged["reports"][0]==release["reports"][0]
    prior,current=staged["reports"][1],release["reports"][1]
    for key in ("binary","flight","graph_nodes","grid_sha256","units","evidence_sha256"):
        assert prior[key]==current[key],key
    assert current["timing"]["session_gap_s"]["n"]==prior["timing"]["session_gap_s"]["n"]==97
    assert current["timing"]["session_gap_s"]["sum_s"]<prior["timing"]["session_gap_s"]["sum_s"]
    assert release["wall"][1]["with_replay_s"]<release["wall"][0]["with_replay_s"]
    probe=d["bridge"]
    a,b=probe["runs"]
    assert a["hashes"]==b["hashes"] and a["hashes"]["hash:lattice_gpu"]==10
    assert a["median_steady_s"]>b["median_steady_s"] and a["steady_s"]>b["steady_s"]
    assert probe["binary"]==current["binary"]
    assert probe["blocks"]["count"]==52904340
    for key in ("outside_tolerance","nonzero_mismatch","fp32_changed"):
        assert probe["blocks"][key]==0
    assert probe["matched"]==probe["blocks"]["max_abs"]<=1.e-12


def variance(v,release):
    assert not v["enabled"] and v["schema"]==1
    p=v["probe"]
    assert p["primaries"]==1029600 and p["samples"]==21242923 and p["cells"]==5290434
    assert p["source_id_max_mismatch"]==p["angular_mismatches"]==p["zero_changes"]==p["float32_changed"]==0
    assert p["max_abs_voxel_MeV"]<1e-12
    assert len(set(v["archive_samples"]))==2
    trials=v["summaries"]
    full=trials["allstrata48"]
    a,b=full["receipts"]
    assert len(a)==len(b)==sum(full["segments"])==48 and full["photons_per_arm"]==49420800
    for j,arm in enumerate((a,b)):
        assert arm==trials["strata48"]["receipts"][j]+trials["extra48"]["receipts"][j]
        assert all(not r["instrumented"] and r["grid_MeV"]>0 for r in arm)
        assert math.isclose(statistics.median(r["seconds"] for r in arm if r["index"]>0),
                            full["timing"]["steady_s"][j],rel_tol=1e-12)
    seeds=[r["seed"] for r in a]
    assert seeds==[r["seed"] for r in b] and len(set(seeds))==48
    assert not set(seeds)&set(release["arms"][0]["seeds"])
    assert all(r["strata"]==650 and r["strength"]==48 and r["binary"]==p["receipt"]["binary"] for r in b)
    assert p["receipt"]["binary"] not in {t["binary"] for t in release["reports"]}
    lines=rows(v["paired"]["lines"])
    assert len(lines)==66*6
    for axis in "XYZ":
        for metric in ("valley","mean_peak","pvdr"):
            matches=[r for r in lines if r["axis"]==axis and r["metric"]==metric]
            vals=[(float(r["reference_se"])/float(r["candidate_se"]))**2/
                  full["timing"]["steady_ratio"] for r in matches]
            stat=full["lines"][axis][metric]
            assert len(vals)==stat["count"] and stat["unsupported"]==0
            assert math.isclose(statistics.median(vals),stat["time_adjusted_proxy"]["median"],rel_tol=1.e-12)
    assert trials["extra48"]["regions"]["target"]["time_adjusted_proxy"]["median"]<.95
    assert len(rows(v["cross"]["archive"]))==3*99
    assert len(rows(v["cross"]["lines"]))==3*66*3
    assert len(rows(v["cross"]["frozen"]))==66
    nested=v["sensitivity"]
    assert nested["outer"]==len(nested["draws"])==512 and nested["inner"]==128
    assert nested["counts"]==full["segments"]
    for i,axis in enumerate(nested["axes"]):
        for j,metric in enumerate(nested["metrics"]):
            values=[r[i][j] for r in nested["draws"]]
            assert all(math.isfinite(g) and g>0 for g in values)
            info=nested["summary"][axis][metric]
            target=full["lines"][axis][metric]["time_adjusted_proxy"]["median"]
            assert math.isclose(info["point"],target,rel_tol=1e-12)
            assert sum(g>=info["threshold"] for g in values)==info["above"]
            q=statistics.quantiles(values,n=40,method="inclusive")
            assert all(math.isclose(x,y,rel_tol=1.e-12) for x,y in
                       zip((q[0],q[19],q[-1]),info["quantiles"],strict=True))
    y=full["lines"]["Y"]["valley"]["time_adjusted_proxy"]["median"]
    print("Synthetic only. Y efficiency",round(y,4),"standard error multiplier",round(1/math.sqrt(y),4))


def verify():
    warm,main,stats,hardware,study=load()
    review_pair(warm,main,stats,transport=True)
    diagnostic(hardware)
    handoff(hardware,main)
    variance(study,main)
    for key,values in (("transport_s",main["arms"]),("through_report_s",main["wall"]),
                       ("with_replay_s",main["wall"])):
        a,b=[t[key] for t in values]
        print(key,round(a,3),round(b,3),round((1-b/a)*100,2),"% time saved")


if __name__=="__main__":verify()
