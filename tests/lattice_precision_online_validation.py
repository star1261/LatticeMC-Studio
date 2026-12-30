"""Fixed-budget reference and independent trajectory tests for regional-v1.

Synthetic positive segment arrays only. This never runs transport or a device.
"""
from __future__ import annotations

import argparse
from functools import lru_cache
import hashlib
import inspect
import json
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np
import scipy

STUDIO = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(STUDIO))
import lattice_precision_monitor as policy
from settings import check

SEED = 20261227
REFERENCE = 65536
TRAJECTORIES = 512
BUDGET = 100
TICKS = tuple(i for i in range(1,BUDGET+1) if policy.is_check(i,BUDGET))
SCENARIOS = ("stable","borderline","noisy","switching","skewed")
NOMINAL = np.array([20.,20.,20.,1.,20.])
LIMITS = np.array([2.,2.,2.,3.,3.])
LINE = dict(id="1–2",owner=0,direction="Y",samples=5,offset=0,step_mm=1.,
            left=[0],gap=[2,1,3],right=[4])


def stream(rng,scenario,size):
    """Five measured positions per segment. All analytic means remain fixed."""
    def lognormal(cv):
        sigma = np.sqrt(np.log1p(cv*cv))
        return rng.lognormal(-sigma*sigma*.5,sigma,(size,BUDGET))

    field = np.empty((size,BUDGET,5))
    field[:,:,0] = 20.*lognormal(.008)
    field[:,:,4] = 20.*lognormal(.008)
    if scenario=="switching":
        field[:,:,1] = 1.01*lognormal(.18)
        field[:,:,2] = lognormal(.18)
        field[:,:,3] = 1.01*lognormal(.18)
    else:
        field[:,:,1] = 1.65*lognormal(.01)
        field[:,:,3] = 1.65*lognormal(.01)
        if scenario=="skewed":
            # 10% of the independent segments have a large positive increment.
            increment = (rng.random((size,BUDGET))<.10).astype(float)-.10
            field[:,:,2] = lognormal(.035)+increment
        else:
            field[:,:,2] = lognormal({"stable":.035,"borderline":.11,"noisy":.23}[scenario])
    return field


def readings(mean):
    # Independent, direct implementation for the synthetic shape.
    field = mean.astype("<f4").astype(float)
    a,b = field[...,0],field[...,4]
    peak = (a+b)*.5
    low = np.min(field[...,1:4],axis=-1)
    return np.stack((a,b,peak,low,peak/low),axis=-1)


def reference(scenario,index):
    rng = np.random.default_rng([SEED,1,index])
    samples = np.empty((REFERENCE,len(TICKS),5))
    for start in range(0,REFERENCE,1024):
        values = stream(rng,scenario,min(1024,REFERENCE-start))
        means = np.cumsum(values,axis=1)[:,np.array(TICKS)-1,:]/np.array(TICKS)[None,:,None]
        samples[start:start+len(values)] = readings(means)
    lo,hi = np.quantile(samples,[.025,.975],axis=0)
    error = np.maximum(np.abs(lo-NOMINAL),np.abs(hi-NOMINAL))*100/NOMINAL
    return {n:row for n,row in zip(TICKS,error,strict=True)}


def control():
    return policy.Monitor(arms=["gpu"],budget=BUDGET,regions=[],lines=[LINE],scale=1.,
                          mass=np.ones(5),lookup=np.arange(5)[:,None],weights=np.ones((5,1)))


def trial(fields):
    # A segment is represented by two complete 50-packet rows. Legacy is
    # deliberately allowed to pass to stress the additional stop gate alone.
    monitor = control()
    for n,field in enumerate(fields,1):
        rows = np.broadcast_to(field,(1,2,5))
        monitor.advance(rows,max(n-5,0),0)
        if monitor.met:
            break
    return monitor.count


def upper95(errors,n):
    z = 1.6448536269514722
    p = errors/n
    return float((p+z*z/(2*n)+z*np.sqrt((p*(1-p)+z*z/(4*n))/n))/(1.+z*z/n))


def evaluate(scenario,index):
    true = reference(scenario,index)
    rng = np.random.default_rng([SEED,2,index])
    sequence = stream(rng,scenario,TRAJECTORIES)
    premature,early,beyond,early_beyond = 0,0,0,0
    at = {n:0 for n in TICKS}
    for raw in sequence:
        n = trial(raw)
        endpoint = readings(raw[:n].mean(axis=0))
        at[n]+=1
        missed = int(np.any(np.abs(endpoint-NOMINAL)*100/NOMINAL>LIMITS))
        beyond += missed
        if n<BUDGET:
            early += 1
            early_beyond += missed
            premature += int(np.any(true[n]>LIMITS))
    upper = upper95(premature,TRAJECTORIES)
    return dict(name=scenario,early=early,at_or_budget=at,premature=premature,
                premature_pct=premature*100/TRAJECTORIES,upper95_pct=100*upper,
                premature_given_early_pct=100*premature/early if early else None,
                any_endpoint_beyond=beyond,early_endpoint_beyond=early_beyond,
                reference_width_pct={n:v.tolist() for n,v in true.items()},
                passed=bool(upper<=.05 and (scenario!="stable" or early>=.9*TRAJECTORIES)))


def run():
    rows = []
    # Same bootstrap weights as production. The weights depend only on
    # predeclared look and RNG seed, so reuse them across synthetic trials.
    @lru_cache(maxsize=len(TICKS))
    def generate(n,draws,seed,parts):
        return original(n,draws,seed,parts)

    original = policy.Draws
    with patch.object(policy,"Draws",lambda n,d,s,parts:generate(n,d,s,tuple(parts))):
        for index,scenario in enumerate(SCENARIOS):
            result = evaluate(scenario,index)
            print(scenario, result["early"],result["premature"],round(result["upper95_pct"],3),
                  flush=True)
            rows.append(result)
    return dict(schema="regional-v1-operational-validation",accepted=all(r["passed"] for r in rows),
                seed=SEED,budget=BUDGET,reference=REFERENCE,trajectories=TRAJECTORIES,rows=rows,
                metrics=["peak_a","peak_b","peak","valley","pvdr"],nominal=NOMINAL.tolist(),
                goals_pct=LIMITS.tolist(),numpy=np.__version__,scipy=scipy.__version__,draws=policy.DRAWS,
                schedule_sha256=hashlib.sha256(inspect.getsource(policy.is_check).encode()).hexdigest(),
                sources={f:hashlib.sha256((STUDIO/f).read_bytes()).hexdigest() for f in
                         ("lattice_precision_monitor.py","lattice_precision_stats.py",
                          "lattice_analysis_stats.py","tests/lattice_precision_online_validation.py")})


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("result",type=Path)
    parser.add_argument("--verify",action="store_true")
    ns = parser.parse_args()
    if not ns.verify:
        check(not ns.result.exists(),"输出文件已存在。")
    data = run()
    raw = (json.dumps(data,ensure_ascii=False,allow_nan=False,indent=2)+"\n").encode()
    if ns.verify:
        check(ns.result.read_bytes()==raw,"分区精度验证记录无法复现。")
    else:
        ns.result.parent.mkdir(parents=True,exist_ok=True)
        with ns.result.open("xb") as f:
            f.write(raw)
    check(data["accepted"],"未达到预设的合成验证目标。")
