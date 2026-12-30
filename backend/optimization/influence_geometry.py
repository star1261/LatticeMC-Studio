"""Local single-sphere perturbations. Accepted rows are geometry drafts only."""
from __future__ import annotations

from copy import deepcopy

import influence_regions as regions
import layout_model as lm
import structures
from settings import check


def explore(ctx,plan,params):
    check(type(params) is dict and set(params)=={"index","shift_mm","diameter_step_mm","avoid","margin_mm"},
          "请设置当前球、位移步长、球径步长和待避让器官。")
    ctx.validate(plan)
    idx=params["index"]
    check(type(idx) is int and 0<=idx<len(plan["spheres"]),"请选择要调整的球。")
    initial=plan["spheres"][idx]
    check(not initial["locked"],"锁定球不能移动或修改球径。")
    shift,step=params["shift_mm"],params["diameter_step_mm"]
    check(lm.numeric(shift,0,50) and lm.numeric(step,0,50) and shift+step>0,
          "位移和球径步长限 0 至 50 mm，至少一项应大于零。")
    margin=params["margin_mm"]
    check(lm.numeric(margin,0,100),"器官避让距离须在 0 至 100 mm 内。")
    avoid=params["avoid"]
    items=regions.select(ctx.meta,avoid,avoid)
    obstacles={i:regions.Obstacle(ctx.g,structures.read_mask(ctx.case,ctx.g,items[i])) for i in avoid}
    rejected=[]
    feasible=[]
    base=lm.diameter(plan,initial)
    # Do not silently require a valid baseline clearance. Moving this single
    # sphere may resolve a newly selected organ constraint.
    for axis,delta in [(None,0)]+([(k,s) for k in range(3) for s in (-shift,shift)] if shift else []):
        for diameter in ([0,-step,step] if step else [0]):
            if not (delta or diameter):continue
            candidate=deepcopy(plan)
            ball=candidate["spheres"][idx]
            if delta:ball["center_mm"][axis]+=delta
            if diameter:ball["diameter_mm"]=base+diameter
            move=dict(axis=axis,offset_mm=delta,change_mm=diameter)
            try:
                review=regions.geometry_review(ctx,candidate,avoid,margin,obstacles)
            except ValueError as exc:
                rejected.append(dict(move,reason=str(exc)))
                continue
            nearest=min((c["gap_mm"] for c in review["clearances"]),default=None)
            surface=ctx.target(ball["target"]).clearance(ball["center_mm"])-lm.diameter(candidate,ball)/2
            feasible.append(dict(move,ball=ball,diameter_mm=lm.diameter(candidate,ball),
                                 beam_mm=lm.aperture(candidate,ball),organ_gap_mm=nearest,
                                 boundary_mm=surface,digest=lm.digest(candidate)))
    return dict(kind="geometry_only",plan=lm.digest(plan),index=idx,accepted=feasible,rejected=rejected,
                requires_transport=True,machine_verified=False)
