"""Read published synthetic evidence without a simulator, a GPU or a patient archive."""
from hashlib import sha256
import json
import math
from pathlib import Path
import statistics

HERE=Path(__file__).resolve().parent
DATA=HERE.parents[1]/"docs/实测数据"
CASES=("GPU计分预热","GPU计分亿级对照","GPU计分峰谷复核")
INDEX=HERE/"receipts.json"
if not __debug__:raise SystemExit("Run without -O")


def load():
    hashes=json.loads(INDEX.read_bytes())
    assert set(hashes)==set(CASES)
    values=[]
    for name in CASES:
        content=(DATA/(name+".json")).read_bytes()
        assert sha256(content).hexdigest()==hashes[name]
        values.append(json.loads(content))
    return values


def review(proof,n,seed,*,transport=False):
    a,b=proof["arms"]
    before,after=proof["reports"]
    assert [t["version"] for t in proof["wall"]]==["base","new"]
    assert a["seeds"]==[1+(seed-1+618033989*k)%1_000_000_000 for k in range(n)]
    assert a["scoring_grid_shape"]==[153,153,113]
    assert a["scoring_grid_mm"]==[2.25,2.25,3.]
    for key in ("seeds","case_sha256","source_sha256","discrete_sha256","reactions","scoring_grid_shape",
                "scoring_grid_mm","packets","blocks","photons","mode"):
        assert a[key] and a[key]==b[key],key
    assert a["mode"]=="fast-grouped" and a["photons"]==1029600*n
    assert a["blocks"]==2*n and a["packets"]==100*n
    assert a["totals"].keys()==b["totals"].keys()
    for key in a["totals"].keys()-{"min_observed_free_bytes","sampled_board_used_bytes","async_write_s","gap_s"}:
        assert a["totals"][key]==b["totals"][key],key
    for key in ("grid_sha256","evidence_sha256","units","graph_nodes"):
        assert before[key] and before[key]==after[key],key
    assert before["flight"] and after["flight"]
    if transport:
        # This receipt is for a 36-SM board. Only the resident high-energy
        # grid changes. Never exempt the flight totals or the low-energy grid.
        assert before["flight"]["sms"]==36 and before["flight"]["high_blocks"]==108
        assert after["flight"]==dict(before["flight"],high_blocks=144)
        assert proof["wall"][0]["returned_bytes"]==proof["wall"][1]["returned_bytes"]
    else:
        assert before["flight"]==after["flight"]
    assert before["binary"]!=after["binary"]
    for arm,t,report in zip((a,b),proof["wall"],(before,after),strict=True):
        assert 0<arm["transport_s"]<=t["through_report_s"]<t["with_replay_s"]<=t["outer_s"]+.01
        assert t["photons"]==n*1029600
        assert len(arm["per_seed_s"])==len(t["returned_bytes"])==n
        assert all(0<v<=5290436*8 for v in t["returned_bytes"])
        assert math.isclose(math.fsum(arm["per_seed_s"]),arm["transport_s"],rel_tol=1e-12)
        for key,x in report["timers_s"].items():
            row=report["timing"][key]
            assert len(x)==row["n"] and all(s>=0 and math.isfinite(s) for s in x)
            assert math.isclose(math.fsum(x),row["sum_s"],rel_tol=1e-12)
            assert math.isclose(statistics.median(x),row["median_s"],rel_tol=1e-12)
        assert report["timing"]["ct_shared_s"]["n"]==1
        assert report["timing"]["snapshot_s"]["n"]==n
    for key in ("blocks_MeV","signals_MeV","energy_MeV","dose"):
        x=proof[key]
        assert x["outside_tolerance"]==x["nonzero_mismatch"]==0 and 0<=x["changed"]<=x["count"]
        assert math.isfinite(x["max_abs"]) and x["max_abs"]>=0
    voxels=153*153*113
    blocks=proof["blocks_MeV"]
    assert blocks["count"]==voxels*2*n and blocks["max_abs"]<=1e-12 and blocks["fp32_changed"]==0
    assert proof["dose"]["count"]==voxels and not proof["dose"]["changed"]
    m=proof["matched"]
    assert m["checked_voxels"]==blocks["count"] and m["max_abs_MeV"]==blocks["max_abs"]
    assert m["outside_fixed_tolerance"]==0 and len(m["regions"])==173
    assert set(m["regions"])==set(a["regions"])==set(b["regions"])
    peak=max(abs(v["change_pct"]) for v in m["regions"].values())
    assert peak==proof["max_region_mean_change_pct"] and peak<1.e-8


def review_pair(short,long,stats,*,transport=False):
    warm,seed=(280388417,280389173) if transport else (271228417,271299173)
    review(short,2,warm,transport=transport)
    review(long,98,seed,transport=transport)
    assert not set(short["arms"][0]["seeds"]) & set(long["arms"][0]["seeds"])
    assert [r["binary"] for r in short["reports"]]==[r["binary"] for r in long["reports"]]
    a,b=stats["base"],stats["new"]
    assert a["receipt"]!=b["receipt"] and a["stream"]==b["stream"]
    for key in ("first_rse_segment","first_joint_segment","state","remaining","photons","seed"):
        assert a[key]==b[key],key
    assert b["photons"]==100900800 and b["seed"]==seed
    assert b["first_joint_segment"] is None and b["state"]=="budget" and b["remaining"]>0
    assert stats["checkpoints"]==[20,30,40,50,60,70,80,90,98]
    assert stats["paired_items"]==sum(r["total"] for r in b["checks"])
    assert [r["segments"] for r in b["checks"]]==stats["checkpoints"]
    assert all(0<=x<1e-8 for x in stats["max_absolute_change"].values())
    for metric in ("peak","valley","pvdr"):
        rows=[b["axes"][axis][metric] for axis in ("X","Y","Z")]
        assert sum(r["count"] for r in rows)==66
        assert all(0<=r["protected_met"]<=r["empirical_met"]<=r["count"] for r in rows)
    before,after=long["wall"]
    assert after["through_report_s"]<before["through_report_s"]
    if transport:
        assert long["arms"][1]["transport_s"]<long["arms"][0]["transport_s"]
    else:
        assert sum(after["returned_bytes"])<sum(before["returned_bytes"])
    print("Verified",b["photons"],"matched histories and",stats["paired_items"],"monitor comparisons")


def verify():
    review_pair(*load())


if __name__=="__main__":verify()
