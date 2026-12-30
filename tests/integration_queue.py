"""Real paired synthetic runs, repeated after a pause and a publication interruption."""
from __future__ import annotations

import argparse
from copy import deepcopy
import json
from pathlib import Path
import sys
import tempfile
import time
from unittest.mock import patch

import numpy as np
import pydicom

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent),str(HERE)]
import anatomy
import experiment_plan as plan
import experiment_queue as queue
import integration_density
import integration_layout as layouts
import layout_design
import layout_store
import records
import settings as st
import study_job
import study_regions
import synthetic_ct
import synthetic_rois
import volume_export
import workbench


def second_case(root):
    """Change the test scan's origin, CT values and all synthetic instance references."""
    source=root/"second-inputs"
    opts=synthetic_rois.create(source)
    opts["landmarks"]=None
    shift=np.asarray([-118.5,83.25,51.75])
    for path in opts["image"].glob("*.dcm"):
        item=pydicom.dcmread(path)
        if item.Modality=="CT":
            item.ImagePositionPatient=(np.array(item.ImagePositionPatient,float)+shift).tolist()
            values=item.pixel_array.copy()
            if abs(float(item.ImagePositionPatient[2])-synthetic_ct.CENTER[2]-shift[2])<40.:
                values[14:28,40:47]=344
            item.PixelData=values.astype("<u2").tobytes()
        else:
            st.check(item.Modality=="RTSTRUCT","预期合成 RTSTRUCT。")
            for roi in item.ROIContourSequence:
                for c in roi.ContourSequence:
                    c.ContourData=(np.asarray(c.ContourData,float).reshape(-1,3)+shift).ravel().tolist()
        for attr in item.iterall():
            if attr.VR=="UI" and ("InstanceUID" in attr.keyword or "FrameOfReferenceUID" in attr.keyword):
                attr.value=synthetic_ct.uid("second-"+str(attr.value))
        item.file_meta.MediaStorageSOPInstanceUID=item.SOPInstanceUID
        item.save_as(path,enforce_file_format=True)
    curve=source/"curve.csv"
    curve.write_text(integration_density.CURVE,encoding="ascii")
    case=root/"cases"/"ctdense"
    anatomy.extract(destination=case,**opts,calibration_csv=curve,density_width=.02)
    return case


def request(root,threads):
    second=second_case(root)
    choices=[]
    for name in ("lattice","single","arc","woodcock"):
        case,cfg=layouts.prepare(root,name,threads)
        p=cfg["plan"]
        choices.append(dict(case_id=case.name,id=p["id"],revision=p["revision"],sha256=cfg["plan_sha256"]))
    first=root/"cases"/"ctblank"
    st.check(st.sha(first/"scan.i16")!=st.sha(second/"scan.i16") and
             st.read(first/"case.json")["geometry"]["center_mm"]!=st.read(second/"case.json")["geometry"]["center_mm"],
             "验收需要两套不同的合成影像。")
    return dict(name="两例双靶区 · 布球与射束对照",plans=choices,grids=[layouts.BOX],
                packets=[200],seeds=[39107119,514623421],flights=["standard"],engine="pair",
                threads=threads,storage="standard",save_grid=False,segment_packets=100,adaptive=False,margin_mm=10)


def open_app(root):
    app=workbench.Studio(root)
    app.environment["state"]="ready"
    return app


def register(app,q):
    view=queue.action(app,dict(action="preview",spec=q))
    key=queue.action(app,dict(action="register",spec=q,digest=view["digest"]))["id"]
    print("registered",key,view["cost"],flush=True)
    return key


def start(app,key,state):
    queue.action(app,dict(action="start",id=key))
    app.worker.join()
    detail=app.experiments.detail(key)
    print(detail["state"],detail["done"],detail["detail"],flush=True)
    st.check(detail["state"]==state,"实验状态不符。"+detail["detail"])
    return detail


def validate_volume(path,result,cases):
    cfg=result["config"]
    grid=result["grid"]
    with tempfile.TemporaryFile(dir=path.parent) as stream:
        size=volume_export.export(stream,path,cases)
        stream.seek(0)
        with np.load(stream,allow_pickle=False) as z:
            meta=json.loads(str(z["metadata"]))
            st.check(meta["shape"]==grid["shape"] and meta["plan_sha256"]==cfg["plan_sha256"],
                     "三维导出尺寸或版本错误。")
            for arm in st.modes(cfg):
                st.check(z["dose_"+arm].tobytes()==(path/(arm+".f32")).read_bytes(),"三维剂量导出改变了原值。")
            st.check(z["mass_g"].tobytes()==(path/study_job.MASS).read_bytes(),"三维质量导出错误。")
            for i,axis in enumerate("xyz"):
                e=z[axis+"_edges_mm"]
                v=z[axis+"_centers_mm"]
                origin=result["geometry"]["center_mm"][i]
                st.check(np.allclose(e[[0,-1]],origin+np.array(grid["bounds_rel_mm"][i]),rtol=0,atol=1e-10)
                         and np.allclose((e[1:]+e[:-1])/2,v,rtol=0,atol=1e-10),"三维坐标移位。")
    return size


def verify(app,key):
    batch,state=plan.read(app,key)
    summary=json.loads(queue.document(app,key,"summary.json"))
    st.check(state["state"]=="complete" and len(state["done"])==len(batch["tasks"])
             and set(state["done"])=={r["job"] for r in summary["runs"]},"实验结果缺失或重复。")
    for ext in ("csv","html"):
        st.check(len(queue.document(app,key,"summary."+ext))>1200,"导出为空。")
    if "budget" in batch["spec"]:
        import experiment_summary as summary_module
        st.check(summary_module.csv_bytes(list(summary_module.flat(summary))) ==
                 queue.document(app,key,"summary.csv"), "JSON 不能复现汇总 CSV。")
        for m, task in zip(summary["runs"], batch["tasks"], strict=True):
            total = m["photons"] * (len(batch["spec"]["seeds"]) if batch["spec"]["budget"]["basis"] == "all_seeds" else 1)
            st.check(total == task["requested_photons"], "实际物理光子总数与整包样例不一致。")
    for row in batch["tasks"]:
        job=app.completed(row["job"])
        cfg=plan.cfg_for(batch,row)
        result=records.verify(job,app.cases)
        st.check(st.sha(job/records.RECEIPT)==state["done"][row["job"]] and result["config"]==cfg
                 and result["paired"] and result["status"]["segments"]==row["segments"]
                 and "profiles" in result,"计分、归档或初级样本配对错误。")
        ctx=study_regions.Context(app.cases,cfg)
        all_sites=study_job.recalculate(job,app.cases,np.ones(ctx.shape,dtype=bool))
        st.check(all_sites["complete_blocks"]==(ctx.saved_count==ctx.n),"全域重算错误。")
        if 0<ctx.saved_count<ctx.n:
            mask=np.zeros(ctx.n,bool)
            mask[ctx.saved[:10]]=True
            st.check(study_job.recalculate(job,app.cases,mask.reshape(ctx.shape))["complete_blocks"],"已保存区域误差不可用。")
        for arm in st.modes(cfg):
            block=job/arm/study_job.BLOCKS
            st.check((block.stat().st_size if block.exists() else 0)==ctx.saved_count*result["status"]["blocks"]*8,
                     "逐批体素实际大小和预估不符。")
        size=validate_volume(job,result,app.cases)
        print("verified",job.name,cfg["case_id"],result["storage"],ctx.saved_count,"cells",size,"npz bytes",flush=True)
    return dict(key=key,receipts=state["done"],files=state["files"])


def run(root,threads,registration_only,photon_budget=False):
    root.mkdir(parents=True,exist_ok=False)
    root=records.initialize(root)
    version=records.provenance()
    q=request(root,threads)
    app=open_app(root)
    if photon_budget:
        q.pop("packets")
        q["budget"] = dict(photons=[3840000], basis="all_seeds")
    key=register(app,q)
    batch, _ = plan.read(app, key)
    st.check(all(t["packets"] == 200 for t in batch["tasks"]), "主实验每个种子应当为 200 包。")
    extras=[]
    local=dict(spacing_mm=[3.,4.,5.],bounds_rel_mm=[[-81.,80.5],[-76.,75.],[-76.,76.]])
    for mode in ("compact","full"):
        spec = dict(q,name="非整边界 · "+mode,plans=q["plans"][:1],storage=mode,
                    grids=[local],seeds=q["seeds"][:1])
        if photon_budget:
            spec["budget"] = dict(photons=[960000], basis="per_seed")
        else:
            spec["packets"] = [100]
        extras.append(register(app,spec))
    protocol=dict(code=version,script=st.sha(Path(__file__)),experiments=[key,*extras])
    st.write(root/"protocol.json",protocol)
    if registration_only:return
    started=time.monotonic()
    launches=[]
    original=workbench.launch
    def launch(segment,progress):
        job=segment.parent.parent.name
        index=st.read(segment/"request.json")["seed"]
        st.check((job,index) not in launches,"不应重复启动已提交分段。")
        launches.append((job,index))
        print("launch",len(launches),job,index,flush=True)
        original(segment,progress)
        if len(launches)==1:app.experiments.pause(key)
    with patch("workbench.launch",launch):
        paused=start(app,key,"paused")
        first=paused["tasks"][0]["job"]
        st.check(len(launches)==1 and app.history[0]["live"]["packets"]==100,"未在第一段后暂停。")
        case=app.cases/q["plans"][0]["case_id"]
        ctx=layout_design.Context(case)
        later=deepcopy(app.history[0]["config"]["plan"])
        later["name"]="试验期间另存的新修订"
        later["spheres"].reverse()
        st.check(layout_store.save(ctx,later)["revision"]==2,"没有生成方案新修订。")
        app=open_app(root)
        def interrupt(*_):
            raise ValueError("验收注入中断，结果已封存，队列尚未计入。")
        with patch.object(app.experiments,"recover",interrupt):
            disrupted=start(app,key,"error")
        receipt=app.results/first/records.RECEIPT
        st.check("验收注入" in disrupted["detail"] and len(launches)==2 and disrupted["done"]==0
                 and receipt.is_file(),"未在预定位置中断。")
        digest=st.sha(receipt)
        app=open_app(root)
        complete=start(app,key,"complete")
        st.check(st.sha(receipt)==digest and complete["done"]==8 and len(launches)==16
                 and complete["tasks"][0]["attempts"][1]["from_packets"]==100,"已完成任务被重算或丢失。")
        for other in extras:start(app,other,"complete")
    st.check(len(launches)==18 and len(app.history)==10,"任务总数或计算段数量错误。")
    app=open_app(root)
    results=[verify(app,group) for group in [key,*extras]]
    st.check(records.provenance()==version,"实验中代码版本改变。")
    st.write(root/"verified.json",dict(experiments=results,launches=launches,elapsed_s=time.monotonic()-started,
              protocol_sha256=st.sha(root/"protocol.json")))
    print("PASS",len(results),"experiments",len(launches),"segments",flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("--threads",type=int,default=16)
    parser.add_argument("--registration-only",action="store_true")
    parser.add_argument("--photon-budget", action="store_true", help="Set the same schedule via the two photon budget modes")
    args=parser.parse_args()
    run(args.root.resolve(),args.threads,args.registration_only,args.photon_budget)
