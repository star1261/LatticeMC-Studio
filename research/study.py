"""Offline summary of explicitly selected small paired studies.

Invoke from the Studio directory with python -B -m research.study spec.json.
Only complete, equal-source, fixed-packet pairs can contribute. The same
physical image with a second layout must be listed as secondary.
"""
from __future__ import annotations

import argparse
from collections import Counter
import hashlib
from pathlib import Path
import re

import measure
import records
import settings as st
from settings import check
from . import repeatability as rs


REGIONS = ("肿瘤", *rs.KINDS, "核心与中点之比")


def conditions(spec):
    check(type(spec) is dict and set(spec) == {"schema","layouts"} and spec["schema"] == 1,
          "需要版本为 1 的小样本清单。")
    rows = spec["layouts"]
    check(isinstance(rows,list) and rows, "至少需要一种布点。")
    jobs = set()
    primary = set()
    for row in rows:
        check(type(row) is dict and set(row) == {"group","role","ids"} and
              type(row["group"]) is str and re.fullmatch(r"[A-Z][A-Z0-9]{0,9}",row["group"]) and
              row["role"] in ("primary","secondary"),"请使用字母数字组成的分组代号并标明主分析或补充布点。")
        if row["role"] == "primary":
            check(row["group"] not in primary, "同组只能有一种主分析布点。")
            primary.add(row["group"])
        check(type(row["ids"]) is list and row["ids"],"缺少计算编号。")
        for run in row["ids"]:
            check(type(run) is str and re.fullmatch(st.RUN_ID,run) and run not in jobs,
                  "任务编号无效或重复。")
            jobs.add(run)
    check({r["group"] for r in rows} == primary,"补充布点需要同一影像的主分析。")
    return rows


def subject(group, image, seen):
    # This prevents duplicate grids from being assigned to multiple subjects.
    # It cannot infer whether different scans came from the same patient.
    check(seen.get(group, image) == image, "同一组包含了不同的建模影像。")
    check(all(key == group or digest != image for key,digest in seen.items()),
          "同一建模影像重复列作不同组，请将另一种布点列为补充。")
    seen[group] = image


def fields(tag, data):
    groups = data["statistics"]
    sections = [groups["gtv"],*groups["regions"],groups["core_mid_ratio"]]
    for j,(label,section) in enumerate(zip(REGIONS,sections)):
        if section is None:
            continue
        delta = section["difference"] or {}
        yield dict(分组=tag,区域=label,每端光子数=data["photons"],配对批数=data["blocks"],
                   单位="无量纲" if j==5 else "微戈瑞每百万入射光子",
                   CPU均值=section["cpu"]["mean"],GPU均值=section["gpu"]["mean"],
                   CPU相对标准误=section["cpu"]["rse"],GPU相对标准误=section["gpu"]["rse"],
                   相对差百分数=delta.get("pct"),相对差标准误百分点=delta.get("pct_se"),
                   剂量或比值差=delta.get("delta"),差的标准误=delta.get("se"))


def local_rows(tag, total):
    for q in total["locations"]:
        d = q["difference"]
        yield dict(分组=tag,位置=q["label"],类别=rs.KINDS[q["kind"]],
                   每端入射光子数=total["photons"],CPU_微戈瑞每百万=q["cpu"],GPU_微戈瑞每百万=q["gpu"],
                   相对差百分数=d["pct"],相对差标准误百分点=d["pct_se"],
                   剂量差_微戈瑞每百万=d["delta"],配对标准误_微戈瑞每百万=d["se"])


def build(root, spec):
    seen, layouts, unique = {}, [], set()
    regional, local, single, technical = [], [], [], []
    reports = {}
    for seq, row in enumerate(conditions(spec)):
        runs = [rs.read_run(root,k) for k in sorted(row["ids"])]
        first = runs[0]["data"]
        config = first["config"]
        pitch = first["case"].get("grid_mm")
        case = root / "cases" / config["case_id"]
        image = st.sha(case / "scan.i16")
        subject(row["group"], image, seen)
        layout = (image, hashlib.sha256(st.centers_text(config["points"])).hexdigest(),
                  str(first["case"].get("geometry_sha256", pitch)),
                  tuple(config.get("point_targets", [])),
                  st.canonical(config.get("dose_grid")), config["spectrum"], st.flight(config))
        check(layout not in unique,"重复列出的相同影像与参数，请在一组任务中完成合并。")
        unique.add(layout)
        label = row["group"] + (" · 补充" if row["role"]=="secondary" else "")
        n = len(config["points"])
        tag = label + f" · {n} 球"
        total = rs.pool(runs)
        check(total["worst"] is not None,"没有可用的局部相对差。")
        focus = None
        if len(runs)>1:
            compare = rs.analyze(runs)
            pos = compare["selected"]
            orig = compare["singles"][0]["result"]["locations"][pos]
            new = compare["independent"]["locations"][pos]
            focus = dict(label=orig["label"],first=orig["difference"],later=new["difference"])
            link = f"repeat-{seq+1}.html"
            reports[link] = rs.render(compare)
        else:
            link = "../../results/" + runs[0]["key"] + "/report.html"
        regional.extend(fields(tag,total))
        local.extend(local_rows(tag,total))
        details=[]
        for run in runs:
            m=run["data"]
            g=m["devices"]["gpu"]
            code=run["key"]
            blocks=rs.pool([run])
            digest=run["receipt"]
            single.extend(dict(任务=code,光源种子=m["config"]["seed"],**entry)
                          for entry in fields(tag,blocks))
            check(g["ct_navigation"] in ("studio-rect-1","studio-rect-2")
                  and g["photoelectric"]["data"]=="epics2017",
                  "导航或光电效应配置不一致。")
            boundary=g.get("charged_boundary",{})
            technical.append(dict(分组=tag,任务=code,每端光子=g["photons"],配对包数=m["statistics"]["common_packets"],
                输运步数=g["steps"],光电反应次数=g["photoelectric"]["processed"],
                正平均损失步数=boundary.get("calls"),边界回用平均值次数=boundary.get("overshoot"),
                边界回用平均值残能_MeV=boundary.get("overshoot_mev"),
                阈值内仍有残能次数=boundary.get("subcut"),阈值内残能_MeV=boundary.get("subcut_mev"),
                程序摘要=run["binary"],校验表摘要=digest))
            details.append(dict(id=code,seed=m["config"]["seed"],photons=g["photons"],digest=digest,
                                gtv=m["change_pct"],worst=blocks["worst"]["difference"]["pct"]))
        layouts.append(dict(group=row["group"],role=row["role"],tag=tag,n=n,pitch=pitch,
          spectrum=st.SPECTRUM[config["spectrum"]],virtual=first["case"]["virtual"],
          samples=len(total["locations"]),shots=total["photons"],jobs=total["jobs"],blocks=total["blocks"],
          changes=[v.get("difference") if v else None for v in (total["statistics"]["gtv"],*total["statistics"]["regions"],
                                                total["statistics"]["core_mid_ratio"])],
          absolute=total["absolute"],regional=total["regional_absolute"],worst=total["worst"],link=link,
          focus=focus,details=details))
    counts=Counter(r["role"] for r in layouts)
    book=dict(schema=1,version=st.VERSION,images=counts["primary"],additional=counts["secondary"],
              layouts=layouts,photons=sum(r["shots"] for r in layouts),
              primary_photons=sum(r["shots"] for r in layouts if r["role"]=="primary"),
              runs=sum(r["jobs"] for r in layouts))
    tables={"regions.csv":regional,"positions.csv":local,"runs.csv":single,"technical.csv":technical}
    return book,tables,reports

def html(book):
    import display
    base = (Path(__file__).parent/"study.html").read_text(encoding="utf8")
    check(base.count("@@DATA@@") == 1,"汇总模板有误。")
    return base.replace("@@DATA@@",display.pack(book)).encode("utf8")


def write_study(root, spec, name):
    check(type(name) is str and re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9_-]{0,60}",name),
          "输出名称需要使用字母、数字、中划线或下划线。")
    parent = root/"studies"
    check(parent.resolve()==parent and not (parent/name).exists(),"检查输出位置，请使用新名称。")
    book,tables,reports=build(root,spec)
    page=html(book)
    folder=parent/name
    folder.mkdir(parents=True)
    st.write(folder/"selection.json",spec)
    st.write(folder/"summary.json",book)
    for path,data in tables.items():
        measure.save_csv(folder/path,data)
    for path,data in reports.items():
        st.write(folder/path,data)
    st.write(folder/"index.html",page)
    files={p.name:st.sha(p) for p in sorted(folder.iterdir())}
    st.write(folder/"integrity.json",files)
    return folder


def check_study(root, folder):
    saved = st.read(folder/"integrity.json")
    check(saved=={p.name:st.sha(p) for p in folder.iterdir() if p.name!="integrity.json" and p.is_file()},
          "汇总文件发生变化。")
    spec = st.read(folder/"selection.json")
    book,tables,reports=build(root,spec)
    check(book==st.read(folder/"summary.json") and (folder/"index.html").read_bytes()==html(book),
          "汇总报告无法复算。")
    for name, data in reports.items():
        check((folder/name).read_bytes()==data,"多次计算报告发生变化。")
    for name, data in tables.items():
        rows = [{k:str(v) if v is not None else "" for k,v in row.items()} for row in data]
        check(st.columns(folder/name)==rows,"汇总表不能由任务复算。")
    return book


def main():
    parser=argparse.ArgumentParser(description="汇总同一影像的固定包数双端任务")
    modes=parser.add_mutually_exclusive_group(required=True)
    modes.add_argument("--plan",type=Path,help="任务清单的 JSON 文件")
    modes.add_argument("--check",help="复核已有的汇总目录名")
    parser.add_argument("--name",help="给新汇总起名，结果写入本机数据目录的 studies 文件夹")
    a=parser.parse_args()
    root=records.private_dir().resolve()
    try:
        if a.check:
            parent=root/"studies"
            check(parent.resolve()==parent,"汇总目录不能是链接。")
            folder=records.folder(parent,a.check,r"[a-zA-Z0-9][a-zA-Z0-9_-]{0,60}")
            book=check_study(root,folder)
            print(f"复核通过，共 {book['images']} 份主分析影像、{book['runs']} 次计算。")
        else:
            check(a.name,"请用 --name 指定新汇总的名称。")
            folder=write_study(root,st.read(a.plan),a.name)
            print("已生成本机汇总",folder/"index.html")
    except (OSError,ValueError,TypeError,KeyError,IndexError,ArithmeticError) as exc:
        from workbench import error_text
        parser.exit(1,error_text(exc)+"\n")


if __name__=="__main__":
    main()
