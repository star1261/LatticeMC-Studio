"""Independent check of the frozen 33-ball study. No Studio imports or transport."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path

import numpy as np

PROTOCOL = "32dd8b84b607d26efcd6e8e175671e3cee00f3c452b52c70144d201115b47f83"
CASE = "3a990277c17a1a670456810157ee09c67bf5a030ae3c1e04c306475b8ae9ee2e"
SIZES = (20,30,40,50,60,70,80,90,98)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def checksum(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def close(a,b,label):
    require(math.isclose(float(a),float(b),rel_tol=1e-12,abs_tol=1e-16),label)


def check_stability(tracks, actual, key):
    """Walk backwards from the last checkpoint. Do not reuse the production loop."""
    endpoint = len(SIZES)-1
    values = [t[-1]["status"] for t in tracks]
    valid = [all(t[j]["status"] == "met" for t in tracks) for j in range(len(SIZES))]
    if valid[-1]:
        j = endpoint
        while j and valid[j-1]:
            if any(abs(float(t[j]["value"])-float(t[j-1]["value"])) >
                   float(t[j]["goal"])*float(t[j]["value"])*.01 for t in tracks):
                break
            j -= 1
        length = len(SIZES)-j
        status = "stable" if length >= 3 else "unstable"
        if status == "stable":
            require(actual["start"]==SIZES[j] and actual["confirmed"]==SIZES[j+2] and
                    actual["confirmed_photons"]==1029600*SIZES[j+2], "确认段异常 "+key)
    else:
        length = 0
        status = "insufficient" if "insufficient" in values else "wide"
    first = next((n for n,ok in zip(SIZES,valid) if ok),None)
    require((actual["status"],actual["final_streak"],actual["first_met"]) == (status,length,first),
            "持续状态异常 "+key)


def recompute(info, matrices, series, arm):
    """Rebuild all precursor point estimates from the compact raw energies."""
    mass = matrices["mass"]
    signals,voxels = matrices[arm+"_signals"],matrices[arm+"_voxels"]
    for j,n in enumerate(SIZES):
        factor = info["scale"]/(n*2)
        for k,region in enumerate(info["regions"]):
            point = math.fsum(signals[:n,k])*factor/region["grams"]
            close(point,series[region["id"],arm][j]["value"],"区域累计均值有误 "+region["id"])
        grid = (voxels[:n].sum(axis=0)*factor/mass).astype("<f4")
        if n==98:
            require(np.array_equal(grid,matrices[arm+"_final"]),"最终剂量与归档不符")
        curve = np.sum(grid[matrices["lookup"]]*matrices["weights"],axis=1)
        for line in info["lines"]:
            start = line["offset"]
            data = curve[start:start+line["samples"]]
            a,b = (max(data[line[side]]) for side in ("left","right"))
            low = min(data[line["gap"]])
            peak = (a+b)*.5
            for metric,value in zip(("peak_a","peak_b","peak","valley","pvdr"),
                                    (a,b,peak,low,peak/low),strict=True):
                key = line["id"]+":"+metric
                close(value,series[key,arm][j]["value"],"连续检查点有误 "+key)


def check_profiles(profile, rows, arms):
    for line in profile["pairs"]:
        label = f'line:{line["a"]}-{line["b"]}:'
        for arm in arms:
            source = line["arms"][arm]
            for key,old in (("peak","peak_mean"),("valley","valley"),("pvdr","pvdr")):
                end = rows[label+key]["arms"][arm]["endpoint"]
                close(end["value"],source[old],label+key)
                close(end["lo"],source["intervals"][old][0],label+key+" 下限")
                close(end["hi"],source["intervals"][old][1],label+key+" 上限")
            for key,index in zip(("peak_a","peak_b","valley"),[*source["peak_indices"],source["valley_index"]]):
                end = rows[label+key]["arms"][arm]["endpoint"]
                close(end["position_mm"],line["step_mm"]*index,label+key+" 位置")
            mid = rows[f'midpoint:site:{line["a"]}-{line["b"]}']["arms"][arm]["endpoint"]
            close(mid["value"],source["mid_sphere"],label+"中点球")
        if len(arms)==2:
            item = rows[label+"pvdr"]["agreement"]
            close(item["value"],line["difference"]["pct"],label+"比值差")
            close(item["lo"],line["difference"]["interval_pct"][0],label+"比值差下限")
            close(item["hi"],line["difference"]["interval_pct"][1],label+"比值差上限")


def check_evidence(evidence, report, earlier):
    manifest = read(report/"receipt.json")
    require(checksum(report/"protocol.json")==PROTOCOL, "需要冻结的合成研究预设")
    protocol = read(report/"protocol.json")
    for name in ("report.json","protocol.json","endpoints.csv","checkpoints.csv","overview.md"):
        require(checksum(report/name)==manifest["files"][name],"报告内容改变 "+name)
    info = read(evidence/"inputs.json")
    require(info["case_digest"]==CASE and checksum(evidence/"inputs.json")==manifest["inputs_sha256"] and
            checksum(evidence/"samples.npz")==manifest["samples_sha256"]==info["samples_sha256"],
            "原始证据或合成体模不匹配")
    result = read(report/"report.json")
    profile = read(earlier)
    arms = result["arms"]
    require(arms == profile["arms"] == info["arms"] and result["sources"]==info["sources"] and
            info["parts"]==[2]*98 and info["photons_per_block"]==514800 and
            not info["adaptive"] and len(profile["pairs"])==66 and profile["ball_count"]==33 and
            len(info["regions"])==182 and profile["resampling"]["draws"]==3000 and
            profile["resampling"]["seed"]==20261226, "33 球样本或抽样方案不同")
    for arm in arms:
        a,b = profile["sources"][arm],result["sources"][arm]
        require(a["receipt_sha256"] == b["receipt_sha256"] and a["packet_digest"]==b["packet_digest"],
                "归档或源光子发生改变")
    require(len({v["packet_digest"] for v in result["sources"].values()})==1,"入射光子不匹配")
    rows = {r["id"]:r for r in result["rows"]}
    require(len(rows)==len(result["rows"])==512 and
            Counter(r["direction"] for r in rows.values() if r["metric"]=="pvdr")==
            {"X":24,"Y":21,"Z":21}, "指标数或方向数异常")
    history = defaultdict(list)
    with (report/"checkpoints.csv").open(encoding="utf-8-sig",newline="") as f:
        for line in csv.DictReader(f):
            history[line["id"],line["arm"]].append(line)
    require(len(history)==len(rows)*len(arms),"逐项历史缺失")
    for label,item in rows.items():
        kind = item["metric"]
        rule = protocol["regions"][{"inner":"shell","outer":"shell","peak_a":"peak","peak_b":"peak"}.get(kind,kind)]
        tracks = []
        for arm in arms:
            track = history[label,arm]
            tracks.append(track)
            require(len(track)==len(SIZES),"检查点数量错误 "+label)
            for n,h in zip(SIZES,track,strict=True):
                require(int(h["segments"])==n==float(h["effective"]) and int(h["photons"])==n*1029600 and
                        int(h["positive"])>=10 and h["mode"]=="pct","段数或单位错误 "+label)
                v,lo,hi = (float(h[k]) for k in ("value","lo","hi"))
                error = 100*max(abs(hi-v),abs(lo-v))/v
                close(error,h["error"],label+" 精度")
                close(h["goal"],rule["precision_pct"],label+" 目标")
                require(h["status"]==("met" if error<=float(h["goal"]) else "wide"),"精度判读异常 "+label)
            for name in ("lo","hi","value","error","goal"):
                close(item["arms"][arm]["endpoint"][name],track[-1][name],label+" 终点")
            check_stability([track],item["arms"][arm]["stability"],label)
        if len(arms)==2:
            check_stability(tracks,item["joint"],label)
            c = item["agreement"]
            lim = rule["agreement_pct"]
            state = ("within" if -lim<=c["lo"]<=c["hi"]<=lim else
                     "beyond" if (c["lo"]>lim or c["hi"] < -lim) else "inconclusive")
            require(c["status"]==state and c["limit"]==lim,"差异判读异常 "+label)
            close(c["value"],100*(float(tracks[0][-1]["value"])/float(tracks[1][-1]["value"])-1),label)
        else:
            require("joint" not in item and "agreement" not in item, "单端不能进行配对")
    with np.load(evidence/"samples.npz",allow_pickle=False) as arrays:
        matrices = {key:arrays[key] for key in arrays.files}
    for arm in arms:
        recompute(info,matrices,history,arm)
    check_profiles(profile,rows,arms)
    print(f'通过。{len(arms)} 端，共 {len(history)*len(SIZES):,} 条检查点记录，'
          '峰谷区间与既有报告吻合。')


if __name__=="__main__":
    parser = argparse.ArgumentParser(description="独立检查冻结的 33 球研究，不运行输运。")
    for name in ("evidence","report","earlier"):
        parser.add_argument(name,type=Path)
    args=parser.parse_args()
    check_evidence(args.evidence,args.report,args.earlier)
