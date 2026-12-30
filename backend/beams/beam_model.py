"""Relative primary-photon fluence for planned beams.

Source intensities are relative photon-number probabilities. The engines
transport unit-weight primaries so that per-million normalization is shared
with the legacy source. No post-hoc multiplication of dose is performed.
"""
from __future__ import annotations

from fractions import Fraction
import math

from settings import check


# The first axis is sin(azimuth), the second cos(azimuth). Elevation
# points along the remaining positive LPS axis. Keep the wire order stable.
PLANES=("XZ","XY","YZ")
MAX_ARCS=32
AZ_BINS,EL_BINS=12,6  # src/CounterSource.hh, per emitted sector


def default():
    return dict(linked=True,diameter_mm=10.,mode="preset",count=24,offset_deg=7.5,
                directions=[],spectrum=[],preset="6mv",fluence="equal")


def positive(x):
    return type(x) in (int,float) and math.isfinite(x) and x>0


def weights(items):
    """Reduce finite decimal relative fluences to exact source integer ratios."""
    check(items and all(positive(x) for x in items),"光子数权重需要是正数。")
    return reduce_ratio([Fraction(str(v)) for v in items])


def reduce_ratio(ratios):
    scale=math.lcm(*(x.denominator for x in ratios))
    integers=[int(x*scale) for x in ratios]
    divisor=math.gcd(*integers)
    result=[x//divisor for x in integers]
    check(sum(result)<=1_000_000_000,"光子数权重比例过细，请减少小数位或使用整数比例。")
    return result


def spot_weights(plan):
    import layout_model as lm
    balls=plan["spheres"]
    mode=plan["beam"]["fluence"]
    if mode=="equal":return [1]*len(balls)
    if mode=="area":
        return reduce_ratio([Fraction(str(lm.aperture(plan,b)))**2 for b in balls])
    return weights([b["weight"] for b in balls])


def directions(beam):
    if beam["mode"]=="preset":return 24
    if beam["mode"]=="arc":return beam["count"]
    if beam["mode"]=="sweep":return 0  # continuous, no discrete direction table
    return len(beam["directions"])


def validate_arcs(arcs):
    """Signed azimuth spans and uniform solid angle between two elevations."""
    check(type(arcs) is list and 1<=len(arcs)<=MAX_ARCS,"连续照射需要 1 至 32 条弧。")
    for i,row in enumerate(arcs,1):
        check(type(row) is list and len(row)==6 and row[0] in PLANES
              and all(type(x) in (int,float) and -360<=x<=360 for x in row[1:5]),
              f"第 {i} 条弧请指定旋转平面、起始角、转角、仰角上下限及权重。")
        _,start,span,lo,hi,weight=row
        check(0<abs(span)<=360 and -90<=lo<=hi<=90 and positive(weight),
              f"第 {i} 条弧转角须非零且不超过一圈，仰角从低到高在 ±90° 内，权重须为正。")
    weights([r[-1] for r in arcs])


def compiled_arcs(beam):
    """Return (arc index, sector index, native row) in travel order.

    Arc weights are totals, even for unequal spans. Each optional row of
    relative intensities partitions the signed span into equal angles.
    Disabled sectors consume neither a source slot nor any photon draws.
    Keep the uniform legacy table byte-for-byte reproducible.
    """
    arcs=beam["arcs"]
    validate_arcs(arcs)
    profiles=beam.get("angular_weights",[[] for _ in arcs])
    check(type(profiles) is list and len(profiles)==len(arcs),"每条弧需要对应一行角度强度。")
    if "tilts" in beam:
        tilts=beam["tilts"]
        check(type(tilts) is list and len(tilts)==len(arcs) and
              all(type(row) is list and len(row)==2 and all(type(x) in (int,float) for x in row)
                  and -90<=row[0]<=90 and -360<=row[1]<=360 for row in tilts),
              "每弧倾角需在 ±90° 内，倾斜方位在 ±360° 内。")
    pieces=[]
    ratios=[]
    for i,((plane,start,span,lo,hi,w),profile) in enumerate(zip(arcs,profiles)):
        check(type(profile) is list and len(profile)<=MAX_ARCS and
              all(type(x) in (int,float) and math.isfinite(x) and x>=0 for x in profile) and
              (not profile or any(profile)),f"第 {i+1} 条弧可填 1 至 32 个非负强度，至少一个大于零。")
        values=[Fraction(str(x)) for x in (profile or [1])]
        total=sum(values)
        for j,value in enumerate(values):
            if not value:continue
            angle=start if j==0 else math.fmod(start+span*j/len(values),360.)
            sweep=span if len(values)==1 else span/len(values)
            check(abs(sweep)>0,"角度分段过细。")
            pieces.append((i,j,[plane,angle,sweep,lo,hi]))
            ratios.append(Fraction(str(w))*value/total)
    check(len(pieces)<=MAX_ARCS,"所有弧合计最多 32 个非零强度区间。")
    return [(i,j,row+[weight]) for (i,j,row),weight in zip(pieces,reduce_ratio(ratios))]


def sampling_bins(beam):
    return AZ_BINS*EL_BINS*len(compiled_arcs(beam)) if beam["mode"]=="sweep" else directions(beam)


def check_samples(beam,counts,photons):
    check(type(counts) is list and len(counts)==sampling_bins(beam)
          and all(type(n) is int and n>=0 for n in counts) and sum(counts)==photons,
          "射束角度计数与实际入射光子数不一致。")
    if beam["mode"]=="sweep":
        for index,(_,_,row) in enumerate(compiled_arcs(beam)):
            if math.sin(math.radians(row[3]))==math.sin(math.radians(row[4])):
                offset=index*AZ_BINS*EL_BINS
                check(not any(n for k,n in enumerate(counts[offset:offset+AZ_BINS*EL_BINS]) if k%EL_BINS),
                      "固定仰角的采样落在无效区间。")
    elif beam["mode"]=="preset":
        check(len(set(counts))==1,"24 个预设方向计数应当相等。")


def validate(beam):
    check(type(beam) is dict,"射束参数无效。")
    sweep=beam.get("mode")=="sweep"
    expected=set(default())|({"arcs"} if sweep else set())
    if sweep and "angular_weights" in beam:expected.add("angular_weights")
    if sweep and "tilts" in beam:expected.add("tilts")
    check(set(beam)==expected and type(beam["linked"]) is bool
          and positive(beam["diameter_mm"]) and beam["diameter_mm"]<150.,
          "射束直径必须为正且小于 150 mm。")
    check(beam["preset"] in ("6mv","6fff","mono") and beam["fluence"] in ("equal","area","custom"),
          "请核对预设能谱与每球光子数分配方式。")
    check(beam["mode"] in ("preset","arc","vectors","sweep") and type(beam["count"]) is int
          and 1<=beam["count"]<=720 and type(beam["offset_deg"]) in (int,float)
          and math.isfinite(beam["offset_deg"]) and abs(beam["offset_deg"])<=360.,
          "请设置 1 至 720 个方向，起始角范围为 ±360 度。")
    directions=beam["directions"]
    check(type(directions) is list and len(directions)<=720 and
          (beam["mode"]=="vectors")==bool(directions),"请核对方向表和射束模式。")
    if sweep:compiled_arcs(beam)
    if directions:
        for row in directions:
            check(type(row) is list and len(row)==4 and all(type(x) in (int,float)
                  and math.isfinite(x) and abs(x)<=1.e6 for x in row[:3])
                  and math.hypot(*row[:3])>1.e-12,"方向需要非零的 LPS 三维向量及光子数权重。")
        weights([row[3] for row in directions])
    spec=beam["spectrum"]
    check(isinstance(spec,list) and (not spec or 2<=len(spec)<=128),"自定义能谱需要 2 到 128 个能量点。")
    if spec:
        prev=0
        for row in spec:
            check(type(row) is list and len(row)==2 and type(row[0]) is int and
                  25<=row[0]<=10000 and row[0]>prev,"能量须为 25 至 10000 keV 的递增整数。")
            prev=row[0]
        weights([w for _,w in spec])


def spectrum_bytes(plan):
    rows=plan["beam"]["spectrum"]
    values=weights([w for e,w in rows])
    text="energy_kev,weight\n"+"".join(f"{row[0]},{w}\n" for row,w in zip(rows,values))
    return text.encode("ascii")


def source_table(plan):
    import layout_model as lm
    def f(x):return format(x,".17g")
    spheres=plan["spheres"]
    beam=plan["beam"]
    lines=[]
    for b,w in zip(spheres,spot_weights(plan)):
        lines.append(f"{f(lm.diameter(plan,b))} {f(lm.aperture(plan,b))} {w}")
    if beam["mode"]=="preset":
        lines.append("0 0 0")
    elif beam["mode"]=="arc":
        lines.append(f'1 {beam["count"]} {f(beam["offset_deg"])}')
    elif beam["mode"]=="sweep":
        arcs=compiled_arcs(beam)
        tilted=any(v[0] for v in beam.get("tilts",[]))
        lines.append(f"{4 if tilted else 3} {len(arcs)} 0")
        for i,_,row in arcs:
            extra="".join(" "+f(v) for v in beam["tilts"][i]) if tilted else ""
            lines.append(f"{PLANES.index(row[0])} "+" ".join(f(v) for v in row[1:5])+f" {row[-1]}"+extra)
    else:
        dirs=beam["directions"]
        lines.append(f"2 {len(dirs)} 0")
        for row,w in zip(dirs,weights([v[3] for v in dirs])):
            lines.append(" ".join(f(x) for x in row[:3])+f" {w}")
    return ("\n".join(lines)+"\n").encode("ascii")
