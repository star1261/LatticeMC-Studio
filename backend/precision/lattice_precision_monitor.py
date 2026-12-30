"""Research-only stopping on complete independent segments, never on individual voxels.

The signed opt-in profile is immutable. The existing 50-packet RSE decision
is an additional prerequisite. Widths here are operational monitoring
statistics, not coverage statements about a data-dependent stopping time.
"""
from __future__ import annotations

from functools import lru_cache
import math

import numpy as np

from lattice_analysis_stats import Draws
from lattice_precision_stats import Fields as ReferenceFields
from settings import check, regional_check as is_check

SCHEMA = "regional-v1"
SEGMENT_PACKETS = 100
MIN_EFFECTIVE = 20
MIN_POSITIVE = 10
STRIDE = 10
REQUIRED = 3
MIN_PACKETS = SEGMENT_PACKETS*(MIN_EFFECTIVE+(REQUIRED-1)*STRIDE)
DRAWS = 3000
SEED = 20261226
ZERO = 1.e-5
# Frozen from lattice_precision_protocol.json. No runtime change to signed jobs
# if somebody edits the exploratory offline preset.
LIMITS = {"target":(.5,5.e-8), "core":(1.,1.e-7), "midpoint":(1.5,1.5e-7),
          "shell":(1.5,1.5e-7), "organ":(1.5,1.5e-7),
          "peak":(2.,2.e-7), "valley":(3.,3.e-7), "pvdr":(3.,None)}
ALIASES = {"peak_a":"peak","peak_b":"peak","inner":"shell","outer":"shell"}
MAX_HISTORY = 128*1024**2
MAX_METRICS = 2048
MAX_TAPS = 1_500_000
NAMES = dict(target="靶区",core="核心",midpoint="中点球",shell="球壳",organ="器官",
             peak_a="第一侧峰",peak_b="第二侧峰",peak="双峰均值",valley="谷值",pvdr="峰谷比")


def _next(n,budget):
    if n>=budget:
        return None
    return min(budget,MIN_EFFECTIVE if n<MIN_EFFECTIVE else n+STRIDE-(n-MIN_EFFECTIVE)%STRIDE)


@lru_cache(maxsize=1024)
def guard_factor(n, look):
    """Conservative dispersion check for repeated looks.

    Under Gaussian independent increments the lower chi-square quantile
    yields a one-sided upper bound for a fixed observable's SD. Spend
    0.05/(k*(k+1)) at look k. This is a guard, not a simultaneous bound for
    selected extrema, skewed transport tallies or their ratio.
    """
    from scipy.special import gammaincinv
    df = n-1
    alpha = .05/(look*(look+1))
    low = 2.*float(gammaincinv(df*.5,alpha))
    check(math.isfinite(low) and low>0,"独立段方差保护系数无效。")
    return 1.959963984540054*max(1., math.sqrt(df/low))


def _fixed_dispersion(fields,arm,n,z):
    """Fixed-location cross-check only. Bootstrap still reselects every extremum.

    The PVDR derivative keeps covariance of numerator and denominator.
    Use the lower guarded denominator; never divide through an unresolved valley.
    """
    signals = fields.arrays[arm+"_signals"]
    voxels = fields.arrays[arm+"_voxels"]
    region = signals*(fields.scale*.5/fields.grams)
    sd = region.std(axis=0,ddof=1)
    if not fields.windows:
        return sd*(z/math.sqrt(n))
    v = fields._curves(fields.arrays[arm+"_final"][None,:])[0]
    indices = []
    for window,fn in zip(fields.windows,(np.argmax,np.argmax,np.argmin),strict=True):
        indices.extend(window[np.arange(len(window)),fn(v[window],axis=1)])
    ids = fields.lookup[indices]
    weights = fields.weights[indices]*(fields.scale*.5/fields.mass[ids])
    means = np.empty((n,len(ids)))
    step = max(1,524288//ids.size)
    for start in range(0,n,step):
        means[start:start+step] = (voxels[start:start+step,ids]*weights).sum(axis=2)
    a,b,d = np.split(means,3,axis=1)
    peak = .5*(a+b)
    k = z/math.sqrt(n)
    u,v,h,low = (q.std(axis=0,ddof=1)*k for q in (a,b,peak,d))
    den = d.mean(axis=0)
    y = np.divide(peak.mean(axis=0),den,out=np.zeros_like(den),where=den>0)
    diff = (peak-d*y).std(axis=0,ddof=1)*k
    safe = den-low
    ratio = np.divide(diff,safe,out=np.full_like(den,np.inf),where=safe>ZERO)
    return np.concatenate((sd*k,np.column_stack((u,v,h,low,ratio)).ravel()))


def _widths(values,samples):
    """Guard non-finite resamples explicitly; never drop zero valley draws."""
    lo,hi = np.full((2,len(values)),np.nan)
    valid = np.isfinite(samples).all(axis=0)
    if valid.any():
        lo[valid],hi[valid] = np.quantile(samples[:,valid],[.025,.975],axis=0)
    return lo,hi


def _tiled_means(draws,signals,voxels,scratch):
    """Same PCG64 rows and same reduction axis as Draws.means, in cache-sized tiles.

    Copy columns once instead of building the full column_stack. Each tile
    preserves every segment, including zero multiplicities and their order.
    Avoid GEMM, which may change the summation tree or contract operations.
    """
    width = signals.shape[1]+voxels.shape[1]
    step = max(1,min(512,1_000_000//max(draws.size,width,scratch)))
    tiles = []
    offset = 0
    for source in (signals,voxels):
        for i in range(0,source.shape[1],128):
            tile = np.ascontiguousarray(source[:,i:i+128])
            tiles.append((slice(offset,offset+tile.shape[1]),tile))
            offset += tile.shape[1]
    rng = draws._random()
    for start in range(0,draws.count,step):
        stop = min(draws.count,start+step)
        w = (draws.cache[start:stop] if draws.cache is not None else draws._next(rng,stop-start))
        out = np.empty((stop-start,width))
        for selection,tile in tiles:
            np.einsum("ij,jk->ik",w,tile,optimize=False,out=out[:,selection])
        yield out


class Fields(ReferenceFields):
    """Use tiled weighted means only for large prefixes. No change to old archive code."""

    def sample(self,arm,n,draws):
        width = len(self.grams)+len(self.mass)
        if n*width<1_500_000 or width<256:
            return super().sample(arm,n,draws)
        signals = self.arrays[arm+"_signals"][:n]
        voxels = self.arrays[arm+"_voxels"][:n]
        result = np.empty((draws.count,len(self.rows)))
        start = 0
        for data in _tiled_means(draws,signals,voxels,self.lookup.size):
            split = len(self.grams)
            regions = data[:,:split]*self.scale/self.grams
            volume = (data[:,split:]*self.scale/self.mass).astype("<f4")
            result[start:start+len(data)] = self.scores(regions,volume)
            start += len(data)
        return result


def measure(fields,arm,n,draws,z):
    points,hits,_ = fields.observed(arm,n)
    guard = _fixed_dispersion(fields,arm,n,z)
    samples = fields.sample(arm,n,draws)
    lo,hi = _widths(points,samples)
    measured = []
    for j,(row,value,count) in enumerate(zip(fields.rows,points,hits,strict=True)):
        key = row["metric"]
        kind = ALIASES.get(key,key)
        pct,absolute = LIMITS[kind]
        mode = "abs" if absolute is not None and min(value,lo[j])<=ZERO else "pct"
        goal = absolute if mode=="abs" else pct
        label = row["id"].rsplit(":",1)[0] if row["role"]=="line" else row["id"]
        item = dict(arm=arm,metric=key,id=label,direction=row.get("direction"),
                    value=float(value) if np.isfinite(value) else None,
                    positive=int(count),mode=mode,error=None,guard=None,goal=goal)
        measured.append(item)
        if count<MIN_POSITIVE:
            item["status"]="sparse"
        elif kind=="pvdr" and (not np.isfinite(lo[j]) or not np.isfinite(guard[j]) or
                               min(points[fields.valley_idx[j]],lo[fields.valley_idx[j]])<=ZERO):
            item["status"]="denominator"
        elif not np.isfinite([lo[j],hi[j],value,guard[j]]).all() or value<=0:
            item["status"]="undefined"
        else:
            scale = 100./value if mode=="pct" else 1.
            width = float(max(abs(value-lo[j]),abs(hi[j]-value))*scale)
            protection = float(guard[j]*scale)
            if not math.isfinite(width) or not math.isfinite(protection):
                item["status"]="undefined"
                continue
            item.update(error=width,guard=protection)
            item["status"] = ("wide" if width>goal else "guard" if protection>goal else "met")
    return measured


def _priority(item):
    if item["status"] in ("sparse","undefined","denominator"):
        return (3,0.)
    excess = max(item["error"],item["guard"])/item["goal"]
    return (1 if excess>1 else 0,excess)


def _short(item):
    return {k:(float(format(v,".12g")) if type(v) is float else v) for k,v in item.items()}


def _reason(item):
    label = NAMES[ALIASES.get(item["metric"],item["metric"])]
    prefix = ("GPU" if item["arm"]=="gpu" else "Geant4")+" "+label+" "+item["id"]
    text = dict(wide="95% 相对半宽超限" if item["mode"]=="pct" else "95% 绝对半宽超限",
                guard="独立段波动仍大",sparse="正信号段不足",undefined="无法估计误差",
                denominator="谷值接近零，无法稳定估计比值",drift="相邻检查点漂移过大")
    return prefix+"，"+text[item["status"]]+"。"


class Monitor:
    """One in-memory monitor per context, replayable from committed blocks alone."""
    def __init__(self, *, arms, budget, regions, lines, scale, mass, lookup, weights,
                 issue=None):
        self.arms = tuple(arms)
        self.budget = budget
        self.width = len(regions)+len(mass)
        self.count = 0
        self.effective = 0
        self.issue = issue
        self.previous = None
        self.streak = 0
        self.checks = []
        self.legacy = (0,0)
        self.summary = []
        self.info = dict(regions=regions,lines=lines,scale=scale,parts=[2]*budget)
        self.grid = dict(mass=mass,lookup=lookup,weights=weights)
        check(self.arms in (("gpu",),("cpu",),("gpu","cpu")) and type(budget) is int and
              budget>0 and math.isfinite(scale) and scale>0,"晶格精度任务配置异常。")
        if not self.issue:
            if not lines:
                self.issue = "没有同靶区且可分辨的近邻谷区。"
            elif weights.size>MAX_TAPS or len(regions)+5*len(lines)>MAX_METRICS:
                self.issue = "连线支撑或统计项超出在线精度内存限制。"
            elif self.width*len(self.arms)*8*(MIN_PACKETS//SEGMENT_PACKETS)>MAX_HISTORY:
                self.issue = "最早三次检查所需独立段历史超过 128 MiB 预算。"
        if not self.issue:
            check(len(mass)>0 and np.isfinite(mass).all() and np.all(mass>0) and
                  all(math.isfinite(r["grams"]) and r["grams"]>0 for r in regions),
                  "区域或连线体素质量异常。")
        self.totals = np.zeros((len(arms),len(mass)))
        self.raw = np.empty((len(arms),0,self.width))

    @property
    def met(self):
        return self.streak>=REQUIRED and not self.issue

    def _accept(self,values):
        count = self.count
        check(isinstance(values,np.ndarray) and values.shape==(len(self.arms),2,self.width) and
              np.isfinite(values).all() and (values>=0).all(),"分区精度需要完整的两批非负能量。")
        if self.raw.shape[1]<count:
            cap = MAX_HISTORY//(8*len(self.arms)*self.width)
            if count>cap:
                self.issue = "独立段历史超过 128 MiB 预算，无法继续判定提前停止。"
                self.raw = np.empty((len(self.arms),0,self.width))
                return
            size = min(self.budget,cap,max(count,MIN_EFFECTIVE,2*self.raw.shape[1]))
            more = np.empty((len(self.arms),size,self.width))
            more[:,:count-1] = self.raw
            self.raw = more
        self.raw[:,count-1] = values[:,0]+values[:,1]
        first = len(self.info["regions"])
        self.totals += values[:,0,first:]
        self.totals += values[:,1,first:]

    def _measure(self):
        n = self.count
        nr = len(self.info["regions"])
        info = dict(self.info,parts=self.info["parts"][:n])
        values = dict(self.grid)
        for j,arm in enumerate(self.arms):
            values[arm+"_signals"] = self.raw[j,:n,:nr]
            values[arm+"_voxels"] = self.raw[j,:n,nr:]
            values[arm+"_final"] = (self.totals[j]*(info["scale"]/(2*n))/values["mass"]).astype("<f4")
        fields = Fields(info,values)
        draws = Draws(n,DRAWS,SEED,info["parts"])
        z = guard_factor(n,len(self.checks)+1)
        return [item for arm in self.arms for item in measure(fields,arm,n,draws,z)]

    def _record(self,measured):
        bad = [row for row in measured if row["status"]!="met"]
        worst = max(measured,key=_priority)
        legacy_ok = self.legacy[0]>=2
        ready = not bad and legacy_ok
        drift = False
        if ready and self.previous is not None:
            for item,old in zip(measured,self.previous,strict=True):
                delta = abs(item["value"]-old)
                if item["mode"]=="pct":
                    delta = delta/item["value"]*100.
                if delta>item["goal"]:
                    worst = dict(item,status="drift",drift=delta)
                    drift = True
                    break
        self.previous = [r["value"] for r in measured] if ready else None
        self.streak = (1 if drift else self.streak+1) if ready else 0
        insufficient = any(r["status"] in ("undefined","sparse","denominator") for r in bad)
        if bad or drift:
            reason = _reason(worst)
        elif not legacy_ok:
            reason = "原有分区相对标准误尚未连续两次达标。"
        elif self.met:
            reason = "原有标准误与全部晶格精度目标均已连续达标。"
        else:
            reason = "本次符合目标，等待后续检查点确认。"
        entry = dict(segments=self.count,streak=self.streak,legacy_met=legacy_ok,
                     total=len(measured),remaining=len(bad),insufficient=insufficient,
                     drift=drift,worst=_short(worst),reason=reason)
        self.checks.append(entry)
        groups = {}
        for row in measured:
            k = ALIASES.get(row["metric"],row["metric"])
            groups.setdefault((row["arm"],k),[]).append(row)
        self.summary = [dict(arm=arm,metric=key,count=len(rows),
                             remaining=sum(r["status"]!="met" for r in rows),
                             worst=_short(max(rows,key=_priority)))
                        for (arm,key),rows in groups.items()]

    def advance(self,values,legacy_streak,legacy_remaining):
        check(not self.met and self.count<self.budget,"达到晶格精度目标或预算后出现了额外分段。")
        check(type(legacy_streak) is int and legacy_streak>=0 and
              type(legacy_remaining) is int and legacy_remaining>=0 and
              not (legacy_streak and legacy_remaining),"原有分区精度判定无效。")
        self.count += 1
        if not self.issue:
            try:
                self._accept(values)
            except ValueError:
                self.count -= 1
                raise
            if not self.issue:
                self.effective = self.count
        self.legacy = (legacy_streak,legacy_remaining)
        if legacy_streak<2 or self.issue:
            self.streak = 0
            self.previous = None
        if not self.issue and is_check(self.count,self.budget):
            self._record(self._measure())

    def report(self):
        n = self.count
        latest = self.checks[-1] if self.checks else {}
        reason = self.issue or latest.get("reason","正在收集独立种子段。")
        if self.issue:
            state = "insufficient"
        elif self.met:
            state = "met"
        elif n>=self.budget:
            state = "budget"
            reason = "已到包数上限。"+reason
        elif not latest:
            state = "warmup"
        elif latest["insufficient"]:
            state = "insufficient"
        elif self.streak:
            state = "confirming"
        else:
            state = "running"
            if latest["streak"] and n!=latest["segments"]:
                reason = "原有标准误重新超限，需重新连续确认。"
        if self.issue and n>=self.budget:
            reason = "已到包数上限。"+reason
        return dict(schema=SCHEMA,state=state,reason=reason,minimum=MIN_EFFECTIVE,
                    received=n,effective=self.effective,
                    evaluated=latest.get("segments",0),required=REQUIRED,streak=self.streak,
                    next=None if self.issue or self.met else _next(n,self.budget),
                    remaining=None if self.issue else latest.get("remaining"),legacy_met=self.legacy[0]>=2,
                    legacy_streak=self.legacy[0],legacy_remaining=self.legacy[1],
                    budget=self.budget,worst=None if self.issue else latest.get("worst"),
                    summary=[] if self.issue else self.summary,
                    draws=DRAWS,seed=SEED,checks=list(self.checks))
