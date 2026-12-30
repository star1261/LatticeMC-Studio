"""Summaries of verified experiment jobs. Independent seeds are the repeat unit."""
from __future__ import annotations

from collections import defaultdict
import csv
import io
import math
import statistics

import display
import ui
import experiment_resources as resources
import records
import settings as st
import study_measure

METRICS=("mean_uGy_per_million","d2","d50","d95","d98","volume_mean","core_mid_ratio","pvdr",
         "line_peak","line_valley","max_gradient")


def maximum(items):
    return max((x for x in items if x is not None),default=None)


def extract(job,row,result,attempts):
    cfg=result["config"]
    status=result["status"]
    estimates=[a["resources"] for a in attempts if "resources" in a]
    elapsed=math.fsum(t["seconds"] for t in estimates) if estimates and len(attempts)==len(estimates) else None
    arms={arm:dict(transport_s=device["transport_s"],device=device["device"],
                   rss_bytes=resources.resident(job,arm),dose_sha256=device["dose_sha256"])
          for arm,device in result["devices"].items()}
    active=cfg["adaptive"]
    cost=dict(wall_s=elapsed,disk_bytes=resources.bytes_used(job),
              disk_peak_bytes=maximum(t["disk_peak_bytes"] for t in estimates),
              device_peak_bytes=maximum(n for t in estimates for n in t["device_peak_bytes"].values()),
              sampled=bool(estimates))
    stop="fixed" if not active else "precision" if status["met"] else "limit"
    scores=[]
    for cell in study_measure.csv_rows(result):
        if cell["role"]=="site":continue
        area=result["locations"][cell["region"]]
        cell.update(name=area["label"],kind=area.get("kind"),score_id="r"+str(cell["region"]))
        scores.append(cell)
    for ratio in result["ratios"]:
        for arm in arms:
            estimate=(ratio["stats"] or {}).get(arm,{})
            scores.append(dict(arm=arm,owner=ratio["owner"],role="ratio",kind="core_mid",
                name="核心均值 / 几何中点区均值",score_id="m"+str(ratio["core"]),
                coverage_state="full" if ratio["complete"] else "incomplete",
                core_mid_ratio=estimate.get("mean"),se=estimate.get("se"),rse=estimate.get("rse")))
    for pair in result.get("profiles",{}).get("pairs",[]):
        for arm,v in pair["arms"].items():
            scores.append(dict(arm=arm,owner=pair["owner"],role="line",kind="pvdr",
                name=f"连线 {pair['a']}–{pair['b']}",score_id="p"+str(pair["midpoint_site"]),
                coverage_state=pair["state"],pvdr=v["pvdr"],se=(v["error"] or {}).get("pvdr"),
                line_peak=v.get("peak_mean"),line_valley=(v.get("valley") or {}).get("dose"),
                max_gradient=abs(v["gradient"]["slope"]) if "gradient" in v else None,reason=v["reason"]))
    return dict(job=job.name,template=row["template"],packets=row["packets"],seed=row["seed"],
                **({"source_ledger":result["source_ledger"]} if "source_ledger" in result else {}),
                **({"reused":row["reuse"]} if "reuse" in row else {}),
                flight=row["flight"],actual_packets=status["packets"],photons=status["photons"],
                stop=stop,pending=status["pending"] if stop=="limit" else [],arms=arms,cost=cost,scores=scores)


def aggregate(rows,expected):
    groups=defaultdict(list)
    for item in rows:
        groups[item["template"],item["packets"],item["flight"]].append(item)
    result=[]
    for (template,packets,flight),items in groups.items():
        seeds=[i["seed"] for i in items]
        st.check(len(items)==len(expected) and set(seeds)==set(expected),"重复实验的随机种子缺失或重复。")
        fields=defaultdict(list)
        for item in items:
            keys=set()
            for s in item["scores"]:
                key=(s["arm"],s["score_id"],s["name"],s["owner"],s["role"],s.get("kind"),s["coverage_state"])
                st.check(key not in keys,"同一任务的统计区域重复。")
                keys.add(key)
                fields[key].append(s)
        scores=[]
        for (arm,rid,name,owner,role,kind,state),series in fields.items():
            st.check(len(series)==len(items),"重复实验的统计区域或覆盖状态不一致。")
            data={}
            for metric in METRICS:
                if not any(metric in s for s in series):continue
                values=[s[metric] for s in series if s.get(metric) is not None]
                n=len(values)
                # Never present an available-case mean as an all-seed estimate.
                all_present=n==len(items)
                data[metric]=dict(n=n,mean=statistics.fmean(values) if all_present else None,
                    se=statistics.stdev(values)/math.sqrt(n) if all_present and n>1 else None)
            scores.append(dict(arm=arm,score_id=rid,name=name,owner=owner,role=role,kind=kind,
                               coverage_state=state,coverage=series[0].get("coverage"),metrics=data))
        result.append(dict(template=template,packets=packets,flight=flight,seeds=seeds,scores=scores))
    return result


def flat(data):
    for job in data["runs"]:
        view=data["templates"][job["template"]]
        base=dict(experiment=data["id"],job=job["job"],case_id=view["case_id"],plan_id=view["id"],
                  plan_name=view["name"],revision=view["revision"],plan_sha256=view["sha256"],
                  spacing_mm=" × ".join(map(str,view["spacing_mm"])),template=job["template"],
                  seed=job["seed"],flight=job["flight"],packets=job["packets"],actual_packets=job["actual_packets"],
                  photons=job["photons"],stop=job["stop"],**job["cost"])
        if "budget" in data.get("spec", {}):
            scheduled = next(v for v in view["samples"] if v["packets"] == job["packets"])
            base.update(requested_photons=scheduled["requested_photons"], photon_basis=data["spec"]["budget"]["basis"],
                        planned_per_seed=scheduled["per_seed"], planned_all_seeds=scheduled["all_seeds"])
        for s in job["scores"]:
            yield dict(**base,**job["arms"][s["arm"]],**s)


# Keep the existing field order on JSON replay, irrespective of mapping order.
CSV_COLUMNS = """
experiment job case_id plan_id plan_name revision plan_sha256 spacing_mm template seed flight
packets actual_packets photons stop wall_s disk_bytes disk_peak_bytes device_peak_bytes sampled
transport_s device rss_bytes dose_sha256 region role owner name arm coverage_state coverage volume_ml
x_rel_mm y_rel_mm z_rel_mm r_min_mm r_max_mm cells grams mean_uGy_per_million se rse limit
d2 d50 d95 d98 volume_mean gpu_vs_cpu_pct diff_se_pct_points kind score_id core_mid_ratio
pvdr line_peak line_valley max_gradient reason
requested_photons photon_basis planned_per_seed planned_all_seeds
""".split()


def csv_bytes(rows):
    def safe(s):
        return "'"+s if isinstance(s,str) and s.lstrip().startswith(("=","+","-","@")) else s
    fields = {k for row in rows for k in row}
    headers = [k for k in CSV_COLUMNS if k in fields] + sorted(fields.difference(CSV_COLUMNS))
    buffer=io.StringIO(newline="")
    writer=csv.DictWriter(buffer,fieldnames=headers,lineterminator="\r\n")
    writer.writeheader()
    for row in rows:writer.writerow({k:safe(v) for k,v in row.items()})
    return buffer.getvalue().encode("utf-8-sig")


def render(data):
    page=ui.read("experiment-report.html")
    packed={k:data[k] for k in ("id","name","templates","groups","runs","units","spec")}
    if "influence" in data:packed["influence"]=data["influence"]
    return page.replace("@@DATA@@",display.pack(packed)).encode("utf-8")


def write(root,batch,state,rows,*,comparison=None):
    st.check([i["job"] for i in rows]==[r["job"] for r in batch["tasks"]] and
             len(rows)==len(state["done"]),"汇总任务数量或顺序和登记清单不符。")
    data=dict(schema="lattice-experiment-results-1",id=batch["id"],name=batch["spec"]["name"],
              spec=batch["spec"],design_sha256=state["digest"],templates=[t["view"] for t in batch["templates"]],
              inputs=[t["cfg"] for t in batch["templates"]],conditions=batch["tasks"],
              version=batch["version"],estimates=batch["cost"],receipts=state["done"],attempts=state["attempts"],
              units="µGy / 10⁶ incident photons",runs=rows,groups=aggregate(rows,batch["spec"]["seeds"]))
    if comparison is not None:data["influence"]=comparison
    files={}
    def publish(name,body):
        path=root/name
        if path.exists():
            st.check(records.regular(path).read_bytes()==body,"已有实验汇总不一致，已保留现有文件。")
        else:
            temp=root/("publish-"+records.identifier())
            st.write(temp,body)
            temp.rename(path)
        files[name]=st.sha(path)
    publish("summary.json",st.canonical(data))
    publish("summary.csv",csv_bytes(list(flat(data))))
    publish("summary.html",render(data))
    return files
