"""Post-processing on the scored field only. Never modifies a CT or a tally.

A line is sampled from one centre to the other in physical mm. Interpolation
is trilinear between actual cell centres, including a clipped last cell. An
outer half-cell holds its own centre value. Nothing is extrapolated beyond
the physical scoring box. Block uncertainty is conditional on fixed extrema.
"""
from __future__ import annotations

import csv
import io
import math

import numpy as np

import paired
import settings as st
import study_measure
import study_regions

SCHEMA="line-dose-1"
METHOD=dict(interpolation="trilinear at physical cell centres, hold in outer half-cell",
            spacing="2 * ceil(max(abs(axis displacement)/axis pitch)) equal intervals",
            peaks="max in each closed core along the centre line",
            valley="min strictly between the two sphere surfaces",
            pvdr="arithmetic mean of two sampled peaks / sampled valley",
            ties="peaks nearest their respective centres, valley nearest midpoint then first",
            gradient="largest absolute adjacent slope along line, signed from a to b",
            uncertainty="paired batch delta method, locations fixed after selection",
            radial="recorded core and shell mass means, indexed by site",
            normalization="microgray per million incident photons",position="LPS mm")


def points(spec,axes,xyz):
    """Eight storage indices and interpolation weights per physical point."""
    xyz=np.asarray(xyz,dtype="f8")
    st.check(xyz.ndim==2 and xyz.shape[1]==3 and np.isfinite(xyz).all(),
             "连线坐标应为有限的三维物理位置。")
    idx=np.zeros((len(xyz),1),dtype=np.int64)
    weight=np.ones_like(idx,dtype="f8")
    for x,centres,n,(lo,hi) in zip(xyz.T,axes,spec["shape"],spec["bounds_rel_mm"],strict=True):
        st.check(np.all((lo<=x)&(x<hi)) and len(centres)==n,"连线超出计分网格。")
        right=np.searchsorted(centres,x)
        left=np.maximum(right-1,0)
        right=np.minimum(right,n-1)
        t=np.divide(x-centres[left],centres[right]-centres[left],
                    out=np.zeros_like(x),where=right!=left)
        # Collapse exact centres and roundoff at knots. A zero-weight
        # neighbour must never make an otherwise saved point unavailable.
        t=np.clip(t,0.,1.)
        left=np.where(t>=1.-1.e-13,right,left)
        right=np.where(t<=1.e-13,left,right)
        t=np.where(left==right,0.,t)
        idx=np.concatenate([idx*n+side[:,None] for side in (left,right)],axis=1)
        weight=np.concatenate([weight*(1.-t[:,None]),weight*t[:,None]],axis=1)
    return idx,weight


def path(spec,axes,a,b,radius_a,radius_b):
    """The exact midpoint is always a sample. The grid uses half-open bounds."""
    a,b=np.asarray(a,dtype="f8"),np.asarray(b,dtype="f8")
    d=b-a
    length=math.dist(a,b)
    st.check(length>0. and min(radius_a,radius_b)>0.,"球心距和球半径须为正。")
    item=dict(length_mm=length,radii_mm=[radius_a,radius_b],
              search_mm=[radius_a,length-radius_b],step_mm=None,samples=0,state="full")
    bounds=np.asarray(spec["bounds_rel_mm"])
    if np.any(np.minimum(a,b)<bounds[:,0]) or np.any(np.maximum(a,b)>=bounds[:,1]):
        item["state"]="outside"
        return item,None
    half=max(1,math.ceil(max(abs(d)/np.asarray(spec["spacing_mm"]))))
    n=2*half
    s=np.linspace(0.,length,n+1)
    xyz=a+(np.arange(n+1,dtype="f8")/n)[:,None]*d
    xyz[0]=a
    xyz[-1]=b
    xyz[half]=(a+b)*.5
    ids,weights=points(spec,axes,xyz)
    item.update(step_mm=length/n,samples=n+1)
    tol=1.e-10*max(1.,length)
    left=np.flatnonzero(s<=radius_a+tol)
    right=np.flatnonzero(s>=length-radius_b-tol)
    gap=np.flatnonzero((s>radius_a+tol)&(s<length-radius_b-tol))
    if length<=radius_a+radius_b+tol:
        item["state"]="touching"
    elif gap.size==0:
        item["state"]="no_sample"
    else:
        # Test the containing cells, not only interpolation neighbours.
        cells=np.floor((xyz-bounds[:,0])/spec["spacing_mm"]).astype("i8")
        np.minimum(cells,np.asarray(spec["shape"])-1,out=cells)
        interior=(cells[gap]!=cells[0]).any(1)&(cells[gap]!=cells[-1]).any(1)
        item["state"]="full" if np.any(interior) else "coarse"
    return item,(ids,weights,xyz,s,left,gap,right)


def fixed_error(ids,weights,grams,regions,values,indices,step):
    """One vector per complete batch. Do not treat voxels as replicates."""
    if values is None:return None
    chosen=np.asarray(indices,dtype=int)
    selection=ids[chosen]
    ix=regions[chosen] if regions is not None else selection
    # Load only the five stencils after checking coverage for the entire path.
    block=values[:,ix]
    samples=(block*(weights[chosen]/grams[selection])[None,:,:]).sum(axis=2)
    a,b,low,start,end=samples.T
    peak=(a+b)*.5
    if low.mean()<=0:return None
    ratio,_=paired.estimate(peak,low)
    slope=(end-start)/step
    return dict(pvdr=ratio["se"],peak=paired.estimate(peak)[0]["se"],
                valley=paired.estimate(low)[0]["se"],
                slope=float(slope.std(ddof=1)/math.sqrt(len(slope))),blocks=len(slope))


def sample(item,p,field,origin,*,grams=None,index=None,raw=None,factor=1.):
    if p is None:return dict(dose=[],reason=item["state"],pvdr=None,error=None)
    ids,w,xyz,s,left,gap,right=p
    dose=(field[ids]*w).sum(axis=1)
    st.check(np.isfinite(dose).all() and dose.min()>=0.,"连线剂量无效。")
    step=item["step_mm"]
    slope=np.diff(dose)/step
    g=int(np.argmax(np.abs(slope)))
    def point(i):
        return dict(index=int(i),s_mm=float(s[i]),lps_mm=(xyz[i]+origin).tolist(),dose=float(dose[i]))
    result=dict(dose=dose.tolist(),mid=point(len(s)//2),
                gradient=dict(slope=float(slope[g]),s_mm=float(.5*(s[g]+s[g+1])),
                              lps_mm=((xyz[g]+xyz[g+1])*.5+origin).tolist()),
                reason=item["state"],pvdr=None,error=None)
    if item["state"]!="full":return result
    ia=left[np.argmax(dose[left])]
    ib=right[::-1][np.argmax(dose[right[::-1]])]
    near=gap[dose[gap]==np.min(dose[gap])]
    iv=near[np.argmin(np.abs(near-len(s)//2))]
    peak=float(.5*(dose[ia]+dose[ib]))
    result.update(peak_a=point(ia),peak_b=point(ib),valley=point(iv),peak_mean=peak)
    if dose[iv]<=0.:
        result["reason"]="zero_valley"
        return result
    result["pvdr"]=peak/float(dose[iv])
    result["reason"]=None
    result["uncertainty"]="no_blocks"
    if raw is None:return result
    if index is not None:
        keep=np.searchsorted(index,ids)
        if np.any(keep>=len(index)) or not np.array_equal(index[keep],ids):
            result["uncertainty"]="missing_voxels"
            return result
    else:keep=None
    st.check(grams is not None and len(raw)>=2 and factor>0.,"逐批计分数据无效。")
    error=fixed_error(ids,w,grams,keep,raw,[ia,ib,iv,g,g+1],step)
    if error is not None:
        for k in ("peak","valley","slope"):error[k]*=factor
        result.update(error=error,uncertainty=None)
    return result


def compute(record,fields,grams,*,index=None,blocks=None):
    spec=record["grid"]
    _,axes=study_regions.cell_axes(spec)
    origin=np.asarray(record["geometry"]["center_mm"])
    locations=record["locations"]
    cfg=record["config"]
    sites=[r for r in locations if r["role"]=="site"]
    cores={r["a"]:r for r in sites if r["kind"]=="core"}
    radial=[]
    for i,r in sorted(cores.items()):
        bands=sorted([q for q in sites if q["a"]==i and q["b"] is None],
                     key=lambda m:m["rmin_mm"])
        radial.append(dict(ball=i,owner=r["owner"],sites=[q["index"] for q in bands]))
    pairs=[]
    for r in sites:
        if r["kind"]!="midpoint":continue
        a,b=cores[r["a"]],cores[r["b"]]
        st.check(a["owner"]==b["owner"]==r["owner"],"近邻连线不能跨靶区。")
        metric,p=path(spec,axes,a["center"],b["center"],a["rmax_mm"],b["rmax_mm"])
        metric.update(owner=r["owner"],a=r["a"],b=r["b"],midpoint_site=r["index"],
                      a_lps_mm=(origin+a["center"]).tolist(),b_lps_mm=(origin+b["center"]).tolist())
        metric["arms"]={k:sample(metric,p,field,origin,grams=grams,index=index,
                                  raw=(blocks or {}).get(k),factor=study_measure.factor(cfg))
                        for k,field in fields.items()}
        pairs.append(metric)
    return dict(schema=SCHEMA,method=METHOD,pairs=pairs,radial=radial)


def from_archive(root,record,fields=None,grams=None):
    """Only call on a checked, immutable single-grid record."""
    import study_job as job
    n=math.prod(record["grid"]["shape"])
    arms=st.modes(record["config"])
    if fields is None:
        fields={a:job.array(root/(a+".f32"),(n,),"<f4") for a in arms}
    if grams is None:grams=job.array(root/job.MASS,(n,))
    saved=record["cost"]["stored_cells"]
    index=(job.array(root/job.INDEX,(saved,),"<i4")
           if record["storage"]=="standard" and saved else None)
    raw={a:job.array(root/a/job.BLOCKS,(record["status"]["blocks"],saved)) for a in arms} if saved else {}
    return compute(record,fields,grams,index=index,blocks=raw)


def csv_bytes(profiles):
    output=io.StringIO(newline="")
    writer=csv.writer(output,lineterminator="\n")
    writer.writerow(("target_index","ball_a","ball_b","engine","state","length_mm","step_mm",
                     "samples","search_from_mm","search_to_mm","peak_a_ugy","peak_b_ugy",
                     "peak_mean_ugy","valley_ugy","valley_distance_mm","valley_x_lps_mm",
                     "valley_y_lps_mm","valley_z_lps_mm","pvdr","pvdr_se_fixed_sites",
                     "midpoint_sample_ugy","steepest_slope_ugy_per_mm","slope_at_mm",
                     "uncertainty_status","normalization"))
    for line in profiles["pairs"]:
        for arm,q in sorted(line["arms"].items()):
            valley=q.get("valley",{})
            gradient=q.get("gradient",{})
            writer.writerow((line["owner"],line["a"],line["b"],arm,q["reason"] or "ok",
                line["length_mm"],line["step_mm"],line["samples"],*line["search_mm"],
                q.get("peak_a",{}).get("dose"),q.get("peak_b",{}).get("dose"),q.get("peak_mean"),
                valley.get("dose"),valley.get("s_mm"),*valley.get("lps_mm",[None]*3),q["pvdr"],
                (q["error"] or {}).get("pvdr"),q.get("mid",{}).get("dose"),gradient.get("slope"),
                gradient.get("s_mm"),q.get("uncertainty") or ("fixed_sites" if q["error"] else "unavailable"),
                "per_million_incident_photons"))
    return output.getvalue().encode("utf-8-sig")
