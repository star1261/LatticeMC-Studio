"""Target-specific layout generation and exact sphere containment in CT masks.

Coordinates are millimetres relative to the verified CT centre. A target is
the union of its labelled native voxel boxes. The boundary distance is to
box faces/edges/corners, not to voxel centres and not an interpolated EDT.
"""
from __future__ import annotations

from copy import deepcopy
import math

import numpy as np
from scipy.ndimage import binary_dilation
from scipy.spatial import cKDTree

import geometry as geo
import layout_model as lm
import settings as st
import structures

check=st.check
EPS=lm.EPS


class Target:
    def __init__(self,g,mask):
        self.mask=np.asarray(mask,dtype=bool)
        self.shape=np.array(g["shape"])
        self.step=geo.spacing(g)
        self.half=geo.half(g)
        check(tuple(self.shape)==self.mask.shape and self.mask.any(),"靶区掩膜为空或轴顺序不正确。")
        self.lo=[]
        self.hi=[]
        for i in range(3):
            hits=np.flatnonzero(self.mask.any(axis=tuple(j for j in range(3) if i!=j)))
            self.lo.append(float(hits[0]*self.step[i]-self.half[i]))
            self.hi.append(float((hits[-1]+1)*self.step[i]-self.half[i]))
        self.center=[(a+b)/2 for a,b in zip(self.lo,self.hi)]
        self.tree=None
        self.radius=float(np.linalg.norm(.5*self.step))

    def contains(self,p):
        ijk=np.floor((np.asarray(p)+self.half)/self.step).astype(int)
        return bool(np.all(ijk>=0) and np.all(ijk<self.shape) and self.mask[tuple(ijk)])

    def _tree(self):
        if self.tree is None:
            # Any path out of the labelled box union crosses the exterior
            # border. Six-neighbour outside boxes plus the CT faces suffice.
            border=binary_dilation(self.mask)&~self.mask
            centers=(np.argwhere(border)+.5)*self.step-self.half
            self.tree=cKDTree(centers)

    def clearance(self,p):
        """Shortest distance to the complement. A tangent sphere is allowed."""
        if not self.contains(p):return None
        self._tree()
        q=np.asarray(p)
        best=float(np.min(self.half-np.abs(q)))
        if not self.tree.n:return best
        # A lower bound for any outside box is distance to its centre
        # minus the half-diagonal. The nearest centre gives an upper bound.
        _,index=self.tree.query(q)
        def distances(x):
            return np.linalg.norm(np.maximum(np.abs(x-q)-.5*self.step,0.),axis=-1)
        best=min(best,float(distances(self.tree.data[index])))
        candidates=self.tree.query_ball_point(q,best+self.radius+EPS)
        if candidates:best=min(best,float(np.min(distances(self.tree.data[candidates]))))
        return max(0.,best)

    def fits(self,p,required):
        if not self.contains(p):return False
        if not required:return True
        if np.any(self.half-np.abs(p)<required-EPS):return False
        self._tree()
        if not self.tree.n:return True
        d,k=self.tree.query(p)
        if d-self.radius>=required-EPS:return True
        close=np.maximum(np.abs(self.tree.data[k]-p)-.5*self.step,0.)
        if float(np.linalg.norm(close))<required-EPS:return False
        return self.clearance(p)+EPS>=required


def boundary_limit(plan,ball):
    row=plan["targets"][ball["target"]]
    if row["boundary"]=="center":return 0.
    return lm.diameter(plan,ball)/2+(row["inset_mm"] if row["boundary"]=="inset" else 0.)


def pitches(t):
    kind,d=t["kind"],t["spacing_mm"]
    if kind=="bcc":basic=[2*d/math.sqrt(3)]*3
    elif kind=="fcc":basic=[d*math.sqrt(2)]*3
    elif kind=="hcp":basic=[d,math.sqrt(3)*d/2,math.sqrt(2/3)*d]
    else:basic=[d]*3
    if t["spacing_mode"]=="basic":return basic,[0.,0.],False
    actual=t["pitch_mm"]
    offset=t["layer_offset_mm"]
    deformed=bool(kind in ("sc","bcc","fcc","hcp") and
                  (not np.allclose(actual,basic,rtol=1.e-9,atol=EPS) or any(offset)))
    return actual,offset,deformed


def lattice(t,target):
    """Conventional cells, ordered from the requested physical anchor out."""
    kind=t["kind"]
    step,delta,_=pitches(t)
    anchor=np.asarray(t["anchor_mm"] or target.center)
    basis=[(0.,0.,0.)]
    if kind=="bcc":basis.append((.5,.5,.5))
    if kind=="fcc":basis.extend(((0.,.5,.5),(.5,0.,.5),(.5,.5,0.)))
    check(kind in ("sc","bcc","fcc","hcp"),"规则排列方式无效。")
    candidates=[]
    count=0
    # For FCC/BCC, offset alternating physical half-layers. For SC/HCP,
    # offset alternating whole layers. Compute limits after the shift.
    def indices(i,shift):
        a=math.ceil((target.lo[i]-anchor[i]-shift)/step[i]-1.e-10)
        b=math.floor((target.hi[i]-anchor[i]-shift)/step[i]+1.e-10)
        check(b-a<2_000_000,"晶格候选过多，请检查间距和毫米单位。")
        return range(a,b+1)
    for bx,by,bz in basis:
        dz=bz*step[2]
        for z in indices(2,dz):
            odd=int(bz*2) if kind in ("bcc","fcc") else z%2
            dy=by*step[1]+odd*delta[1]
            if kind=="hcp":dy+=odd*step[1]/3
            for y in indices(1,dy):
                dx=bx*step[0]+odd*delta[0]
                if kind=="hcp":dx+=.5*step[0]*(y%2+odd)
                xr=indices(0,dx)
                count+=len(xr)
                check(count<=2_000_000,"晶格候选超过 200 万，请检查间距或靶区。")
                candidates.extend((anchor[0]+x*step[0]+dx,anchor[1]+y*step[1]+dy,
                                   anchor[2]+z*step[2]+dz) for x in xr)
    if not candidates:return
    pts=np.asarray(candidates)
    d2=((pts-anchor)**2).sum(axis=1)
    for i in np.lexsort((pts[:,0],pts[:,1],pts[:,2],np.round(d2,10))):
        yield pts[i].tolist()


def random_centers(row,region):
    """Uniform volume proposals with a recorded, deterministic rejection budget."""
    rng=np.random.default_rng(row["seed"])
    choices=np.flatnonzero(region.mask)
    for _ in range(max(2048,256*row["count"])//256):
        ids=rng.choice(choices,size=256)
        ijk=np.column_stack(np.unravel_index(ids,region.mask.shape))
        for v in (ijk+rng.random((len(ids),3)))*region.step-region.half:
            yield v.tolist()


def separated(plan,ball,existing):
    return all(math.dist(ball["center_mm"],other["center_mm"])+EPS>=
               lm.required_spacing(plan,ball,other) for other in existing)


class Context:
    def __init__(self,case,meta=None):
        self.case=case
        self.meta=meta or st.read(case/"case.json")
        self.sha=st.sha(case/"case.json")
        self.g=geo.validate(self.meta.get("geometry"))
        check(self.g["kind"]==geo.KIND_NATIVE,"方案编辑需要原生 CT。")
        self.rows=lm.targets(self.meta)
        self.loaded={}

    def target(self,index):
        if index not in self.loaded:
            if self.meta.get("structures"):
                mask=structures.read_mask(self.case,self.g,self.rows[index])
            else:
                path=self.case/"gtv.bits"
                check(path.is_file() and not path.is_symlink() and path.stat().st_size==geo.mask_bytes(self.g)
                      and st.sha(path)==self.meta["hashes"]["gtv.bits"],"靶区掩膜已改变。")
                mask=np.unpackbits(np.fromfile(path,dtype="u1"),bitorder="little",
                     count=geo.count(self.g)).reshape(geo.shape(self.g)).astype(bool)
            self.loaded[index]=Target(self.g,mask)
        return self.loaded[index]

    def validate(self,plan):
        return lm.validate(plan,self.meta,self.case.name,self.sha)

    def inspect(self,plan):
        self.validate(plan)
        balls=plan["spheres"]
        issues=[]
        entries=[]
        closest=[None]*len(balls)
        gaps=[None]*len(balls)
        per_target=[[] for _ in self.rows]
        for i,b in enumerate(balls):
            p=b["center_mm"]
            margin=self.target(b["target"]).clearance(p)
            required=boundary_limit(plan,b)
            if margin is None:
                issues.append(dict(code="outside",balls=[i],text=f"球 {i+1} 的球心不在所属靶区内。"))
            elif margin+EPS<required:
                issues.append(dict(code="boundary",balls=[i],
                    text=f"球 {i+1} 距靶区外部 {margin:.4g} mm，需要 {required:.4g} mm。"))
            entries.append(dict(uid=b["uid"],clearance_mm=margin,required_mm=required,
                                surface_clearance_mm=margin-lm.diameter(plan,b)/2 if margin is not None else None,
                                diameter_mm=lm.diameter(plan,b),beam_mm=lm.aperture(plan,b)))
            for j,q in enumerate(balls[:i]):
                dist=math.dist(q["center_mm"],p)
                gap=dist-(lm.diameter(plan,q)+lm.diameter(plan,b))/2
                minimum=lm.required_spacing(plan,b,q)
                for k in (i,j):
                    closest[k]=dist if closest[k] is None else min(closest[k],dist)
                    gaps[k]=gap if gaps[k] is None else min(gaps[k],gap)
                if q["target"]==b["target"]:per_target[b["target"]].append(dist)
                if dist+EPS<minimum:
                    issues.append(dict(code="distance",balls=[j,i],
                        text=f"球 {j+1} 与 {i+1} 相距 {dist:.4g} mm，需要 {minimum:.4g} mm。"))
        for i,item in enumerate(entries):
            item.update(nearest_mm=closest[i],nearest_gap_mm=gaps[i])
        details=[]
        for i,row in enumerate(plan["targets"]):
            pitch,offset,deformed=pitches(row)
            details.append(dict(index=i,name=self.rows[i]["name"],count=sum(b["target"]==i for b in balls),
                                pitch_mm=pitch,layer_offset_mm=offset,deformed=deformed,
                                nearest_mm=min(per_target[i],default=None)))
        if balls:
            import beam_model
            weights=beam_model.spot_weights(plan)
            for entry,w in zip(entries,weights):
                entry.update(fluence=w/sum(weights),weight=w)
        return dict(valid=bool(balls) and not issues,issues=issues,balls=entries,targets=details,
                    min_center_mm=min((x for x in closest if x is not None),default=None),
                    min_gap_mm=min((x for x in gaps if x is not None),default=None))

    def require(self,plan):
        info=self.inspect(plan)
        if info["issues"]:raise ValueError(info["issues"][0]["text"])
        check(info["valid"],"请先添加至少一个晶格球。")
        return info

    def generate(self,plan,owner):
        self.validate(plan)
        check(type(owner) is int and 0<=owner<len(self.rows),"请选择要重新排列的靶区。")
        new=deepcopy(plan)
        settings=new["targets"][owner]
        kind=settings["kind"]
        check(kind!="custom","自定义排列保留现有球，请手动添加或导入。")
        region=self.target(owner)
        original=[b for b in new["spheres"] if b["target"]!=owner or b["locked"]]
        new["spheres"]=original
        retained=sum(b["target"]==owner for b in original)
        limit=min(lm.MAX_SPHERES-len(original),max(0,settings["count"]-retained))
        pool=(random_centers(settings,region) if kind=="random" else lattice(settings,region))
        tested=rejected_boundary=rejected_gap=placed=0
        reserved={b["uid"] for b in original}
        for center in pool if limit else ():
            if placed>=limit:break
            tested+=1
            # The first candidate at a location keeps the historical ID. A
            # moved, locked ball may still hold it when its site is reused.
            key=[plan["id"],owner,center]
            uid="s"+lm.digest(key)[:16]
            for attempt in range(1,lm.MAX_SPHERES+1):
                if uid not in reserved:break
                uid="s"+lm.digest([*key,attempt])[:16]
            check(uid not in reserved,"无法为新球生成唯一编号，请另存方案后重试。")
            b=lm.sphere(owner,center,source="auto",uid=uid)
            if not separated(new,b,original):
                rejected_gap+=1
                continue
            if not region.fits(center,boundary_limit(new,b)):
                rejected_boundary+=1
                continue
            original.append(b)
            reserved.add(uid)
            placed+=1
        info=self.inspect(new)
        info["generation"]=dict(locked=retained,added=placed,tested=tested,
                                boundary=rejected_boundary,spacing=rejected_gap,
                                requested=settings["count"],capacity=lm.MAX_SPHERES)
        return new,info
