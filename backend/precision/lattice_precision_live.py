"""Live RSE continuation for regional-v1 and fixed 100-packet segments.

Never used as the reference for a cold checkpoint or a published archive.
The latter always execute study_measure.status over all unchanged rows.
"""
from __future__ import annotations

import hashlib
import numpy as np

import settings as st
import study_measure
from settings import check


class LiveRSE:
    """Incrementally reproduce the original 50-packet Welford operations.

    Two rows form a completed segment. Advance only if the cumulative raw
    signal file (already checked by study_job) is byte-for-byte the exact
    previous prefix and these two new rows.
    """

    def __init__(self,ctx):
        self.arms = st.modes(ctx.cfg)
        self.means = np.zeros((len(self.arms),len(ctx.regions)))
        self.m2 = np.zeros_like(self.means)
        self.streak = 0
        self.blocks = 0
        self.checks = []
        self.digests = {k:hashlib.sha256() for k in self.arms}
        self.seal = self._seal()

    def _seal(self):
        h = hashlib.sha256(self.means)
        h.update(self.m2)
        h.update(f"{self.blocks}:{self.streak}:{len(self.checks)}".encode())
        for k in self.arms:
            h.update(self.digests[k].digest())
        return h.digest()

    def _append(self,signals,count,digests):
        check(self.seal==self._seal() and self.blocks in (0,2*(count-1)),
              "分区精度原标准误缓存已改变或段号不连续。")
        check(set(signals)==set(self.arms),"原有标准误计算端不完整。")
        pending = {}
        for arm in self.arms:
            raw = signals[arm]
            check(raw.shape==(2*count,self.means.shape[1]) and raw.dtype==np.dtype("<f8"),
                  "逐批区域历史需要每段两行完整双精度信号。")
            rows = np.ascontiguousarray(raw[self.blocks:])
            check(np.isfinite(rows).all() and rows.min()>=0,"区域新增信号出现负值或非有限数。")
            h = self.digests[arm].copy()
            h.update(rows)
            expected = (digests[arm] if digests is not None else
                        hashlib.sha256(np.ascontiguousarray(raw)).hexdigest())
            check(h.hexdigest()==expected,"累计区域信号与独立段前缀不一致。")
            pending[arm] = h
        self.digests = pending

    def extend(self,ctx,signals,count,prior,digests=None,*,fixed=False):
        cfg=ctx.cfg
        supported=(cfg["adaptive"] is False and cfg["scoring"].get("segment_packets",100)==100
                   if fixed else st.regional_precision(cfg))
        check(supported and count==prior["segments"]+1 and
              count<=ctx.cfg["packets"]//100 and st.modes(ctx.cfg)==self.arms,
              "分区精度增量判定不是同一任务的连续分段。")
        self._append(signals,count,digests)
        rows = [r.meta for r in ctx.regions]
        limits = np.array([r["limit"] or 0. for r in rows])
        complete = np.array([r["state"]=="full" for r in rows])
        sites = np.array([r["role"]=="site" for r in rows])
        required = limits>0
        for segment in range(self.blocks//2,count):
            if segment==count-1 and segment:
                check(prior["checks"]==self.checks,"原有标准误检查历史与缓存不一致。")
            for _ in range(2):
                obs = np.asarray([signals[arm][self.blocks] for arm in self.arms])
                self.blocks += 1
                delta = obs-self.means
                self.means += delta/self.blocks
                self.m2 += delta*(obs-self.means)
            se = np.sqrt(np.maximum(self.m2,0.)/(self.blocks*(self.blocks-1)))
            rse = np.divide(se,self.means,out=np.full_like(self.means,np.inf),where=self.means>0)
            usable = (self.means>0)&complete
            satisfied = usable&(rse<=limits)
            eligible = self.blocks*50>=600
            passed = bool(eligible and required.any() and satisfied[:,required].all())
            self.streak = self.streak+1 if passed else 0

            def worst(subset):
                mask = required&subset
                return float(rse[:,mask].max()) if mask.any() and usable[:,mask].all() else None

            self.checks.append(dict(packets=self.blocks*50,eligible=eligible,passed=passed,
                                    streak=self.streak,remaining=int((~satisfied[:,required]).sum()),
                                    region_rse=worst(~sites),worst_rse=worst(sites)))
        pending = []
        for i,arm in enumerate(self.arms):
            for j in np.flatnonzero(required&~satisfied[i]):
                reason = rows[j]["state"] if not complete[j] else "zero" if not usable[i,j] else "above"
                pending.append(dict(arm=arm,index=int(j),reason=reason))

        def dose(kind):
            area = ctx.group(kind)
            if area and area.meta["grams"]>0:
                return float(self.means[0,area.meta["index"]]*study_measure.factor(ctx.cfg)/
                             area.meta["grams"])
            return None

        core,mid = dose("core"),dose("midpoint")
        self.seal = self._seal()
        return dict(segments=count,blocks=self.blocks,packets=count*100,
                    photons=count*100*st.photons_per_packet(ctx.cfg["points"]),
                    met=self.streak>=2,streak=self.streak,core=core,mid=mid,
                    ratio=core/mid if core is not None and mid else None,
                    region_rse=self.checks[-1]["region_rse"],worst_rse=self.checks[-1]["worst_rse"],
                    pending=pending,checks=list(self.checks))
