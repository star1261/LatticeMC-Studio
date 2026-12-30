"""Synthetic two-grid acceptance. Exercise real Studio dispatch, pause, resume, and replay."""
from __future__ import annotations

import argparse
from pathlib import Path
import sys
import time
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent),str(HERE)]
import accuracy_run
import integration_dose_grid
import longjob
import records
import settings as st
import workbench


def prepare(root, threads):
    root.mkdir(parents=True, exist_ok=False)
    records.initialize(root)
    key = accuracy_run.prepare(root,"native")
    inputs = st.example(root/"cases",key)
    cfg = dict(inputs,engine="pair",adaptive=True,packets=700,save_grid=True,threads=threads,
               seed=102455873,dose_grid=integration_dose_grid.TRIALS["fine"][1])
    matched = dict(cfg,adaptive=False,packets=250,long_run=True,seed=496107871,
                   dose_grid=integration_dose_grid.TRIALS["matched"][1])
    data = dict(code=records.provenance(),script=st.sha(Path(__file__)),case=st.sha(root/"cases"/key/"case.json"),
                jobs=[dict(name="fine", request=cfg, plan=[600,100]),
                      dict(name="matched", request=matched, plan=[100,150])])
    for row in data["jobs"]:
        st.check(st.segment_plan(st.validated(dict(row["request"],long_run=True),root/"cases")) == row["plan"],
                 "检查点安排与预期不符。")
    st.write(root/"protocol.json", data)
    print("REGISTERED",st.sha(root/"protocol.json"),flush=True)


def ready(root):
    studio=workbench.Studio(root)
    studio.environment["state"]="ready"
    return studio


def wait(app, key, expected):
    app.worker.join()
    job, = [r for r in app.history if r["id"]==key]
    print(key,job["state"],job["detail"],flush=True)
    st.check(job["state"]==expected, "工作台状态异常。"+job["detail"])
    return job


def exercise(root, row, verify_only):
    cfg = row["request"]
    case = root/"cases"/cfg["case_id"]
    app = ready(root)
    find = [job for job in app.history if job["config"]["seed"]==cfg["seed"]]
    st.check(len(find)<=1, "同一组输入存在多个任务。")
    if verify_only:
        st.check(find and find[0]["state"]=="complete","尚未运行到结束。")
    note = root/(row["name"]+"-pause.json")
    if not find:
        original = workbench.launch

        def interrupt(stage, progress):
            original(stage,progress)
            app.pause(stage.parent.parent.name)

        with patch.object(workbench,"launch",side_effect=interrupt):
            key = app.run(cfg)
            item = wait(app,key,"paused")
    else:
        item, = find
        key = item["id"]
    path = app.results/key
    approved = dict(cfg,long_run=True)
    st.check(item["config"] == approved == st.read(path/"request.json"), "任务参数未按预期锁定。")
    if item["state"] != "complete":
        check = longjob.restore_live(path,approved)
        if check["segments"] == 1 and not note.exists():
            st.check(check["packets"]==row["plan"][0], "暂停点与预期不符。")
            st.write(note,dict(job=key,packets=check["packets"],head=st.sha(path/longjob.HEAD)))
        app = ready(root)
        app.resume(key)
        wait(app,key,"complete")
    st.check(note.exists() and st.read(note)["job"]==key, "缺少首次暂停记录。")
    result = records.verify(path,app.cases)
    a = result["long_run"]
    st.check(a["segment_packets"]==row["plan"] and a["packets"]==cfg["packets"]
             and a["seed_list"] == [st.segment_config(approved,k)["seed"] for k in range(2)]
             and result["matched"] and all(m["photons"]==a["photons"] for m in result["devices"].values()),
             "双端样本总数、种子或分段不一致。")
    grid = integration_dose_grid.compare(path,case,result,row["name"])
    print("REPLAYED",row["name"],a["packets"],a["photons"],a["met"],grid["arms"],flush=True)
    return dict(name=row["name"],job=key,receipt=st.sha(path/records.RECEIPT),pause=st.sha(note),
                grid=grid,status=a)


def main(root, digest, verify_only):
    start=time.monotonic()
    p = root/"protocol.json"
    data = st.read(p)
    st.check(st.sha(p)==digest and data["code"]==records.provenance() and
             data["script"]==st.sha(Path(__file__)) and data["case"]==st.sha(root/"cases"/"ctnative"/"case.json"),
             "登记或源码不同。")
    rows = [exercise(root,row,verify_only) for row in data["jobs"]]
    output = root/"verified.json"
    if not output.exists() and not verify_only:
        st.write(output,dict(jobs=rows,protocol=digest,elapsed_s=time.monotonic()-start))
    result=st.read(output)
    st.check(data["code"]==records.provenance() and result["protocol"]==digest==st.sha(p)
             and result["jobs"]==rows, "原始输入或复算结果变化。")
    print("VERIFIED",st.sha(output),result["elapsed_s"],flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--action", choices=("prepare","run","verify"),required=True)
    parser.add_argument("--threads",type=int,default=8,choices=range(1,17))
    parser.add_argument("--digest")
    args=parser.parse_args()
    if args.action=="prepare":
        prepare(args.output.resolve(),args.threads)
    else:
        main(args.output.resolve(),args.digest,args.action=="verify")
