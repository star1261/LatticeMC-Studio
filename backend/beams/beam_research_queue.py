"""Create separate, verified queue fixtures for a synthetic direction study."""
from __future__ import annotations

import argparse
from copy import deepcopy
import hashlib
from pathlib import Path
import shutil

import anatomy
import beam_research
import layout_design
import layout_model as lm
import layout_store
import records
import settings as st


CASE="ctsynthetic"
MARKER="queue-phantom.json"


def _id(prefix,data):
    return prefix+lm.digest(data)[:16]


def _write_arm(folder,source,base,plan,row,case_sha):
    records.initialize(folder)
    case=folder/"cases"/CASE
    case.mkdir()
    for name in ("case.json",*anatomy.FILES):
        shutil.copyfile(records.regular(source/name),case/name)
    anatomy.verify(case)
    ctx=layout_design.Context(case)
    st.check(ctx.sha==case_sha,"复制后合成病例的摘要不符。")
    draft=deepcopy(plan)
    draft["beam"]=beam_research.apply(plan["beam"],row["path"])
    draft.update(id=_id("p",[case_sha,draft["beam"]]),name="晶格方向筛选 "+row["id"])
    sealed=layout_store.save(ctx,draft)
    cfg=st.validated(lm.configure(base,sealed),case.parent)
    layout_store.require_snapshot(ctx,cfg)
    st.check(all(cfg[k]==v for k,v in base.items()) and sealed["spheres"]==plan["spheres"]
             and sealed["sampling"]==plan["sampling"] and st.ct_acceleration(cfg)=="fast-grouped",
             "方向以外的任务输入发生改变。")
    for i in range(len(st.segment_plan(cfg))):
        part=st.segment_config(cfg,i)
        st.check(st.validated(part,case.parent,segment=True)==part,"分段请求未通过核验。")
    marker=folder/MARKER
    st.write(marker,dict(case_sha=ctx.sha,shape=ctx.g["shape"],config=cfg))
    return dict(folder=folder.name,path=row["id"],marker_sha256=st.sha(marker),
                request_sha256=lm.digest(cfg),plan_sha256=cfg["plan_sha256"],
                source_table_sha256=hashlib.sha256(lm.source_text(sealed)).hexdigest())


def prepare(source,output,*,seed=263307101,packets=200):
    """Read the queue_bench fixture only. Never modify an input or existing output."""
    source=Path(source).resolve(strict=True)
    output=Path(output).resolve()
    st.check(not output.exists() and not output.is_relative_to(source)
             and not output.is_relative_to(st.HOME) and output.parent.is_dir(),
             "请指定合成病例和程序目录之外的新输出目录。")
    marker=records.regular(source/MARKER)
    marker_sha=st.sha(marker)
    old=st.read(marker)
    original=old["config"]
    st.check(original["case_id"]==CASE and "plan" not in original
             and original["engine"]=="gpu" and original["adaptive"] is False
             and original["scoring"]["grid"]=={"spacing_mm":"native"},
             "仅接受无附加计划、固定光子数、原生网格的合成 CT 基准。")
    case=records.folder(records.folder(source,"cases","cases"),CASE,CASE)
    st.check(st.sha(records.regular(case/"case.json"))==old["case_sha"],"合成病例摘要与标记不符。")
    anatomy.verify(case)
    ctx=layout_design.Context(case)
    st.check(old["shape"]==ctx.g["shape"],"合成病例的三轴尺寸与标记不符。")
    base=st.validated(dict(original,seed=seed,packets=packets,flight="grouped"),case.parent)
    plan=lm.initial(CASE,ctx.meta,ctx.sha)
    plan["beam"]["preset"]=base["spectrum"]
    for i,b in enumerate(plan["spheres"]):
        b["uid"]=_id("s",[ctx.sha,i])
    ctx.require(plan)
    report=beam_research.screen(plan,ctx.g,base["scoring"]["grid"])
    by_id={row["id"]:row for row in report["paths"]}
    names=["baseline","candidate1","candidate2"]
    nominal=st.photons_per_packet(base["points"])
    report.update(source_marker_sha256=marker_sha,case_sha256=ctx.sha,
                  protocol=dict(seed=seed,packets=packets,segments=st.segment_plan(base),
                                photons_per_packet=nominal,incident_photons=nominal*packets,
                                spectrum=base["spectrum"],flight=st.flight(base),engine=base["engine"],
                                scoring=base["scoring"]),arms=[])
    output.mkdir()
    for name,choice in zip(names,report["selected"]):
        entry=_write_arm(output/name,case,base,plan,by_id[choice],ctx.sha)
        report["arms"].append(entry)
    st.check(st.sha(marker)==marker_sha and st.sha(case/"case.json")==ctx.sha,
             "生成期间合成基准发生改变。")
    # Publish the complete report last. An interrupted directory is never reused.
    st.write(output/"screen.json",report)
    return report


def main():
    parser=argparse.ArgumentParser(description="为合成 CT 筛选理想圆束方向并输出独立试算输入，不执行输运。")
    parser.add_argument("source",type=Path,help="含 queue-phantom.json 的原始合成基准目录")
    parser.add_argument("--output",type=Path,required=True,help="新输出目录")
    parser.add_argument("--seed",type=int,default=263307101)
    parser.add_argument("--packets",type=int,default=200)
    args=parser.parse_args()
    try:result=prepare(args.source,args.output,seed=args.seed,packets=args.packets)
    except (OSError,TypeError,ValueError,KeyError) as exc:parser.error(str(exc))
    print(result["warning"])
    for arm in result["arms"]:
        print(arm["folder"],arm["path"],result["protocol"]["incident_photons"])


if __name__=="__main__":
    main()
