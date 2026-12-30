"""Verify actual, synthetic HU-calibrated Geant4/GPU transport and dose.

No patient data or scanner-specific calibration. Each invocation needs an
unused directory. All summary checks below are independent of the report.
"""
from __future__ import annotations

import argparse
import math
from pathlib import Path
import sys
import time
import zlib

import numpy as np
import pydicom

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent),str(HERE)]
import anatomy
import calibration
import display
import geometry as geo
import integration_structures
import measure
import records
import settings as st
import structures
import synthetic_ct
import synthetic_rois
import workbench
from rect.nav import density_geometry

TRIALS=("mixed","woodcock","compact","resume","edge","identity","capacity")
CURVE="HU,density_g_cm3\n-1024,.00120479\n-850,.09\n-300,.83\n0,1\n300,1.24\n3000,2.55\n"
IDENTITY="HU,density_g_cm3\n-1024,.00120479\n-980,.00120479\n-660,.30\n-90,1\n64,1.03\n450,1.92\n920,1.92\n"


def prepare(root,name):
    key="ct"+name
    case=root/"cases"/key
    source=root/(name+"-inputs")
    if name=="edge":
        # All voxel pitches have exact binary representations in mm.
        # Multiplying and re-dividing the 14.1 cm exterior by 47 moves it.
        source.mkdir()
        folder=source/"reference"
        x,y,z=synthetic_ct.axes()
        ids=synthetic_ct.write_images(folder,False,grid=(x[7:-7],y,z))
        synthetic_ct.write_structure(folder,ids)
        points=source/"points.fcsv"
        synthetic_ct.write_points(points)
        anatomy.extract(folder,folder,points,case)
        meta=anatomy.verify(case)
        st.check(density_geometry.needs_v3(meta["geometry"]) and "calibration" not in meta,
                 "五材料外边界回归未触及原故障条件。")
        return case
    opts=synthetic_rois.create(source)
    curve=source/"synthetic.csv"
    curve.write_text(IDENTITY if name=="identity" else CURVE, encoding="ascii")
    width=.8 if name=="woodcock" else .02
    if name=="capacity":
        # 251 distinct calibrated bins plus the five immutable base entries.
        # This is a byte-index stress case, not an anatomical phantom.
        for i,path in enumerate(sorted(opts["image"].glob("image-*.dcm"))):
            item=pydicom.dcmread(path)
            hu=310+(np.arange(item.Rows*item.Columns)+i)%251
            hu[0]=-1024  # nominal air reference pixel, does not add a bin
            item.PixelData=(hu+1024).astype("<u2").tobytes()
            item.save_as(path,enforce_file_format=True)
        width=.0001
    if name=="compact":
        for path in sorted(opts["image"].glob("image-*.dcm")):
            item=pydicom.dcmread(path)
            item.RescaleIntercept=-1023.75
            item.save_as(path,enforce_file_format=True)
    anatomy.extract(destination=case,**opts,calibration_csv=curve,density_width=width)
    info=anatomy.verify(case)
    model=info["calibration"]
    if name=="capacity":st.check(len(model["table"])==256,"未使用最高编号。")
    if name=="identity":st.check(len(model["table"])==5,"等效分档应复用原有材料。")
    if name=="woodcock":st.check(model["max_abs_g_cm3"]>0,"未实际合并分档。")
    return case


def verify(job,case,cfg,result,name):
    meta=anatomy.verify(case)
    model=meta.get("calibration")
    grid,gtv,g=measure.geometry(cfg,case)
    shape=tuple(g["shape"])
    volume=math.prod(g["spacing_mm"])
    table=model["table"] if model else [dict(density=d,tissue=i) for i,d in enumerate(anatomy.RHO)]
    if model:
        ids=np.fromfile(case/"ct-media.u8",dtype="u1").reshape(shape)
        hu=np.fromfile(case/"ct-hu.f32",dtype="<f4").reshape(shape)
        axis,knots=np.asarray(model["curve"]["points"]).T
        original=np.interp(hu,axis,knots)
        st.check(np.array_equal(np.array([r["tissue"] for r in table])[ids],grid),
                 "组织分类受密度标定影响。")
        if name=="compact":st.check(np.any(hu!=np.rint(hu)),"未验证小数 HU。")
    else:
        ids=grid
        original=np.array(anatomy.RHO)[grid]
    density=np.array([r["density"] for r in table])[ids]
    for i,rho in enumerate(result["density_g_cm3"]):
        selected=density[grid==i]
        if selected.size:
            measure.close(rho,selected.mean(),"组织平均密度与分档表不同。")
        elif model:
            st.check(rho is None,"未覆盖的组织应不显示密度。")
    mass=volume*.001*density
    measure.close(mass.sum(),original.sum()*volume*.001,"合并前后质量不一致。",rtol=2.e-12)
    if model:
        for axis in display.AXES:
            normal=display.NORMAL[axis]
            cell=shape[normal]//2
            plane=display.Images(job,case.parent,result)
            pixels=zlib.decompress(plane.bytes(axis,cell))
            n=math.prod(plane.dims[axis])
            st.check(np.array_equal(np.frombuffer(pixels[-n:],dtype="u1"),
                                    geo.slice_values(ids,g,axis,cell).ravel()) and
                     np.array_equal(np.frombuffer(pixels[-5*n:-n],dtype="<f4"),
                                    geo.slice_values(hu,g,axis,cell).ravel()),
                     "离线图层原始强度或密度编号错误。")
    st.check(result["matched"] and result["statistics"]["paired"] and
             result["devices"]["gpu"]["ct_navigation"]=="studio-rect-3","初级样本或导航版本不匹配。")
    arms={}
    for arm,device in result["devices"].items():
        dose=np.memmap(job/(arm+".f32"),dtype="<f4",mode="r",shape=shape)
        fac=st.DOSE_FACTOR/device["photons"]
        energy=dose.astype("f8")*mass*1000/fac
        if cfg["save_grid"]:
            raw=np.memmap(job/arm/"energy.f64",dtype="<f8",mode="r",shape=shape)
            measure.close(energy,raw,"按实际质量还原的逐格能量错误。",rtol=7.e-8,atol=1.e-15)
            energy=raw
        if model:
            totals=np.bincount(ids.ravel(),weights=energy.ravel(),minlength=len(table))
            measure.close(totals,device["medium_mev"],"分档积分错误。",rtol=1.e-7)
        measure.close(np.bincount(grid.ravel(),weights=energy.ravel(),minlength=5),
                      device["material_mev"],"组织能量积分错误。",rtol=1.e-7)
        measure.close(device["gtv"]["grams"],mass[gtv].sum(),"GTV 质量错误。")
        if meta.get("structures"):
            for obj,row in zip(meta["structures"]["items"],result["structures"],strict=True):
                mask=structures.read_mask(case,g,obj)
                measure.close(row["native"]["grams"],mass[mask].sum(),"多轮廓质量错误。")
                if name=="mixed":
                    mask[31:]=False
                    if mask.any():
                        local=row["independent"]
                        measure.close(local["grams"],mass[mask].sum(),"局部质量错误。")
                        mean=fac*.001*energy[mask].sum()/mass[mask].sum()
                        measure.close(local["arms"][arm]["mean"],mean,"局部能量与剂量积分不一致。",rtol=1.e-7)
                    else:
                        st.check(row["independent"]["arms"][arm] is None,"范围外器官出现数值。")
        arms[arm]=dict(photons=device["photons"],energy_mev=device["total_mev"],
                       gtv_grams=device["gtv"]["grams"],gtv_mean=device["gtv"]["mean"])
    return dict(job=job.name,receipt=st.sha(job/records.RECEIPT),media=len(table),
                occupied=len(np.unique(ids)),shape=g["shape"],total_grams=float(mass.sum()),
                density_error=float(np.max(np.abs(density-original))),
                mass_rel_error=float(mass.sum()/(original.sum()*volume*.001)-1.),arms=arms)


def run(root,trials,threads):
    root.mkdir(parents=True,exist_ok=False)
    cases,results=root/"cases",root/"results"
    results.mkdir()
    versions=records.provenance()
    st.write(root/"protocol.json",dict(trials=trials,threads=threads,versions=versions))
    for name in trials:
        start=time.monotonic()
        case=prepare(root,name)
        cfg=dict(st.example(cases,case.name),packets=100,threads=threads,engine="pair",
                 save_grid=name!="compact")
        if name=="mixed":
            cfg["dose_grid"]=dict(spacing_mm=[3.,4.,5.],
                                  bounds_rel_mm=[[-81.,3.],[-180.,180.],[-195.,195.]])
        if name=="woodcock":
            cfg["flight"]="woodcock"
        if name=="resume":
            cfg.update(long_run=True,adaptive=False,packets=200)
        st.check(records.provenance()==versions,"验证过程中源码发生变化。")
        job=records.request(results,cases,cfg)
        print(name,job.name,flush=True)
        if st.is_long(cfg):
            integration_structures.resumed(job,cases,cfg)
        else:
            workbench.launch(job,lambda *args:None)
            records.finalize(job,cases,measure.evaluate(job,cases,cfg),compact=True)
        saved=records.verify(job,cases)
        summary=verify(job,case,cfg,saved,name)
        st.check(records.provenance()==versions,"验证过程中源码发生变化。")
        summary["seconds"]=time.monotonic()-start
        st.write(root/(name+".json"),summary)
        print("PASS",name,summary,flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--trials",nargs="+",choices=TRIALS,default=list(TRIALS))
    p.add_argument("--threads",type=int,choices=range(1,17),default=8)
    args=p.parse_args()
    st.check(len(args.trials)==len(set(args.trials)),"同一组内不能重复任务。")
    run(args.output.resolve(),args.trials,args.threads)
