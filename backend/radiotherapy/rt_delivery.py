"""Compile MU-weighted RTPLAN segments into an exact moving-aperture sampler.

Restricted model: point photons, uniform fluence per projected square mm per
MU, opaque linearly moving edges. No temporal subdivision or tiny-opening
rejection loop. Records contain no patient position or machine identifier.
"""
from __future__ import annotations

from array import array
import hashlib
import itertools
import math

import numpy as np

import rt_machine as machine
from settings import check

MAX_PIECES = 750_000
CHUNK = 32768


def select(plan, group, number):
    """Select by DICOM number, never by list order. None means all treatment beams."""
    check(type(group) is int and (number is None or type(number) is int), "分次组或射束编号无效。")
    match = [g for g in plan["groups"] if g["no"] == group]
    check(len(match) == 1, "请选择计划中有效的分次组。")
    metersets = match[0]["metersets"]
    chosen = []
    for beam in plan["beams"]:
        key = str(beam["no"])
        if key not in metersets or number is not None and number != beam["no"]:
            continue
        mu = metersets[key]
        check(mu is not None and math.isfinite(mu) and mu >= 0,
              f"射束 {key} 缺少有效的 Beam Meterset，不能推算出束比例。")
        if mu:
            chosen.append((beam, mu))
    check(chosen, "指定分次组或射束没有可用的治疗 MU。")
    return chosen


def _rows(devices, start, end):
    """Each row is ((x lows, x highs), (y lows, y highs)), with edges at t=0,1."""
    base = {a: ([], []) for a in "XY"}
    multi = None
    for name, device in devices.items():
        if name.startswith("MLC"):
            multi = name
        else:
            for k, limits in enumerate(base[name[-1]]):
                limits.append((start[name][k], end[name][k]))
    if not multi:
        yield base["X"], base["Y"]
        return
    dev = devices[multi]
    bounds = dev["bounds"]
    n = dev["pairs"]
    for j in range(n):
        a = [(start[multi][i], end[multi][i]) for i in (j, j+n)]
        b = [(v, v) for v in bounds[j:j+2]]
        x, y = (a, b) if multi == "MLCX" else (b, a)
        yield tuple(lim+[edge] for lim, edge in zip(base["X"], x)), \
              tuple(lim+[edge] for lim, edge in zip(base["Y"], y))


def _breaks(edges):
    # Include low/high crossings too, so an opening can appear and vanish
    # between TWO CLOSED control points without ever being sampled as closed.
    for p, q in itertools.combinations(edges[0]+edges[1], 2):
        d0, d1 = p[0]-q[0], p[1]-q[1]
        if d0*d1 < 0:
            yield d0/(d0-d1)


def _rectangle(x, y, t):
    def limits(axis):
        low = max(a+t*(b-a) for a, b in axis[0])
        high = min(a+t*(b-a) for a, b in axis[1])
        return low, max(low, high)
    return (*limits(x), *limits(y))


def _pieces(beam, a, b):
    for x, y in _rows(beam["devices"], a["positions"], b["positions"]):
        cuts = sorted({0., 1., *_breaks(x), *_breaks(y)})
        for start, stop in zip(cuts, cuts[1:]):
            # An algebraically closed interval can have roundoff-sized
            # endpoint gaps at a crossing. Its interior is authoritative.
            l, rgt, lo, hi = _rectangle(x, y, (start+stop)*.5)
            if l >= rgt or lo >= hi:
                continue
            r, s = _rectangle(x, y, start), _rectangle(x, y, stop)
            w0, h0 = r[1]-r[0], r[3]-r[2]
            w1, h1 = s[1]-s[0], s[3]-s[2]
            # Nonnegative quadratic Bernstein coefficients for the area.
            c0, c1, c2 = w0*h0, .5*(w0*h1+w1*h0), w1*h1
            total = c0+c1+c2
            if total <= 0:
                continue
            check(all(math.hypot(max(abs(z[0]), abs(z[1])), max(abs(z[2]), abs(z[3])))
                      <= machine.MAX_RADIUS_MM for z in (r, s)),
                  "开野超出水箱模型的径向范围，未裁剪射野。")
            yield ((stop-start)*total/3, start, stop, c0/total, (c0+c1)/total, *r, *s)


class Delivery:
    def __init__(self, plan, group, number, spectrum, poll=lambda: None):
        self.head = machine.PhotonHead(spectrum)
        beams = select(plan, group, number)
        check(sum((len(b["frames"])-1)*max(d["pairs"] for d in b["devices"].values())
                  for b, _ in beams) <= MAX_PIECES, "整组的叶片区间过多，请改为单束模拟。")
        shape = array("d")
        geometry = []
        segments = []
        reports = []
        for beam, mu in beams:
            mode = self.head.check_beam(beam, beams[0][0])
            frames = beam["frames"]
            first = len(segments)
            for cp, (a, b) in enumerate(zip(frames, frames[1:])):
                if cp % 32 == 0:
                    poll()
                seg = len(segments)
                dmu = mu*a["step"]
                integral = 0.
                if dmu:
                    for piece in _pieces(beam, a, b):
                        check(len(shape) < MAX_PIECES*14, "开野分段过多，请改为单束模拟。")
                        integral += piece[0]
                        shape.extend((seg, piece[0]*dmu, *piece[1:]))
                geometry.append(machine.geometry(beam, a))
                segments.append(dict(beam=beam["no"], cp=cp, mu=dmu, area_mm2=integral,
                                     mu_mm2=integral*dmu, gantry=a["gantry"],
                                     delta=a["gantry_delta"], fraction=a["fraction"]))
            reports.append(dict(no=beam["no"], kind=beam["kind"], mu=mu, fluence=mode,
                                sad_mm=beam["sad_mm"], travel_deg=beam["travel_deg"],
                                mlc=next((k for k in beam["devices"] if k.startswith("MLC")), None),
                                mu_mm2=math.fsum(s["mu_mm2"] for s in segments[first:])))
        check(len(shape), "选中射束没有有效开口，未启动输运。")
        self.geometry = np.asarray(geometry, dtype=np.float64)
        self.pieces = np.frombuffer(shape, dtype=np.float64).reshape(-1, 14)
        self.cdf = np.cumsum(self.pieces[:, 1])
        total = math.fsum(s["mu_mm2"] for s in segments)
        check(total > 0 and math.isclose(self.cdf[-1], total, rel_tol=1e-9), "开口面积与 MU 积分不一致。")
        self.cdf /= self.cdf[-1]
        from rt_water_profiles import frame
        self.summary = dict(group=group, beam=number, beams=reports, segments=segments,
                            fixed_frame=frame(beams),
                            head=self.head.description(), mu=math.fsum(mu for _, mu in beams),
                            mu_mm2=total, pieces=len(self.cdf),
                            no_mu=sum(s["mu"] == 0 for s in segments),
                            excluded=plan.get("excluded", 0))

    @staticmethod
    def stream(seed):
        check(type(seed) is int and 1 <= seed <= 10**9, "请使用 1 至 10 亿之间的整数种子。")
        return np.random.Generator(np.random.PCG64([0x4D4C43, seed]))

    def sample(self, rng, count):
        """Conditional on transmission, not equal samples per CP or per MU."""
        # All seven uniforms for one history are consecutive. Rechunking
        # changes neither the source stream nor the primary ordinal.
        u = rng.random((count, 7))
        ix = np.searchsorted(self.cdf, u[:, 0], side="right")
        p = self.pieces[ix]
        seg = p[:, 0].astype(np.intp)
        k = (u[:, 1] >= p[:, 4]).astype(np.intp)+(u[:, 1] >= p[:, 5])
        # Order statistics of 3 uniforms have densities 3*B_{k,2}.
        f = np.sort(u[:, 2:5], axis=1)[np.arange(count), k]
        t = p[:, 2]+f*(p[:, 3]-p[:, 2])
        bounds = p[:, 6:10]+f[:, None]*(p[:, 10:14]-p[:, 6:10])
        xy = bounds[:, ::2]+u[:, 5:]*(bounds[:, 1::2]-bounds[:, ::2])
        return seg, t, xy

    def write_source(self, path, count, seed, progress=lambda done: None):
        """Stream SHA-bound little-endian f64 entrance positions and directions."""
        check(type(count) is int and count > 0, "光子数无效。")
        rng = self.stream(seed)
        counts = np.zeros(len(self.geometry), dtype=np.int64)
        sha = hashlib.sha256()
        with path.open("xb") as out:
            for start in range(0, count, CHUNK):
                n = min(CHUNK, count-start)
                seg, t, xy = self.sample(rng, n)
                rays = self.head.rays(self.geometry[seg], t, xy[:, 0], xy[:, 1])
                counts += np.bincount(seg, minlength=len(counts))
                sha.update(rays)
                out.write(memoryview(rays).cast("B"))
                progress(start+n)
        check(counts.sum() == count and path.stat().st_size == 48*count, "入射记录数有误。")
        return dict(rays_sha256=sha.hexdigest(), counts=counts.tolist())
