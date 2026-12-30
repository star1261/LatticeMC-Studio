"""Private, disposable fixtures. No real CT, no calculation engine and no GPU."""
from __future__ import annotations

from pathlib import Path
import sys

import numpy as np

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent),str(HERE)]
import import_case
import influence_api as api
import influence_cache as cache
import influence_regions as regions
import layout_api
import layout_model as lm
import layout_store
import settings as st
import synthetic_rois
import workbench


def create(root):
    paths=synthetic_rois.create(root/"inputs")
    text=paths.pop("landmarks").read_text(encoding="utf-8")
    text=text.replace(",P3,,",",P3,GTV=GTV-B,").replace(",P4,,",",P4,GTV=GTV-B,")
    key,_,_=import_case.prepare(root,image=str(paths["image"]),roi=paths["roi"],
                                targets=paths["targets"],organs=paths["organs"])
    app=workbench.Studio(root)
    app.environment.update(state="ready")
    ctx=layout_api.context(app,key)
    plan=layout_api.imported(ctx,lm.initial(key,ctx.meta,ctx.sha),0,text,"fcsv")
    for i,b in enumerate(plan["spheres"]):b["locked"]=i==0
    plan=layout_store.save(ctx,plan)
    params=dict(seed=999999989,segments=4,selected=[2,3,4],avoid=[],margin_mm=0.)
    return app,ctx,plan,params


def fabricated(space,seeds):
    """Algebra-only fixture with two uneven targets and constant background."""
    n=len(space.index)
    scale=space.mass*(space.segment_photons/space.scale)
    components=np.ones((24,4,n))/(24*4)
    for i,amplitude in enumerate((1.05,.95,1.32,.70)):
        cells=space.positions_for(space.cores[i])
        components[:,i,cells]+=amplitude/24
    keys=np.arange(components.size,dtype="<u4")
    energy=(components*scale).ravel()
    # One deposit per synthetic key. Accumulate the independent ordinary
    # grid in row order and record its exact per-addition residual.
    ordinary=np.zeros(n)
    rounding=np.zeros(n)
    for row in energy.reshape(-1,n):
        ordinary,error=cache.block_sum(ordinary,row)
        rounding+=error
    audit=np.stack((rounding,np.zeros(n),np.full(n,len(keys)//n)))
    delta,closure=cache.recompose(keys,energy,ordinary,space,audit)
    assert delta==0 and closure<=1.e-12
    for seed in seeds:
        out=cache.directory(space,create=True)/str(seed)
        out.mkdir()
        for name,data in zip(cache.FILES,(keys,energy,ordinary,audit),strict=False):
            data.tofile(out/name)
        st.write(out/cache.FILES[-1],b"test only")
        entry=dict(schema=cache.FORMAT,seed=seed,source=space.key,engine="1"*64,
                   photons=space.segment_photons,per_component=space.segment_photons//96,
                   files={k:st.sha(out/k) for k in cache.FILES},entries=len(keys),delta_MeV=0.,closure_MeV=closure)
        st.write(out/"receipt.json",entry)
        st.write(out/"receipt.sha256",st.sha(out/"receipt.json").encode())
