"""Repeatability of equal-model paired irradiations on the same image.

All computations use primary tallies, not HTML values or colored slices.
Transport must be fixed length within a job. Across jobs, equal 50-packet
blocks are pooled directly; a separate summary excludes the initial run
that selected a location for follow-up.
"""
from __future__ import annotations

import hashlib
from pathlib import Path
import re

import numpy as np

import paired
import records
import settings as st
from settings import check

ARMS = ("gpu", "cpu")
KINDS = ("核心", "内壳", "外壳", "近邻中点")


def _proof(folder):
    items = []
    for line in (folder / "proof.txt").read_text(encoding="utf8").splitlines():
        digest, name = line.split("  ", 1)
        check(re.fullmatch("[0-9a-f]{64}", digest), "计算库指纹格式不符。")
        items.append((Path(name).name, digest))
    check(items and items[0][0] == "lattice_gpu", "缺少计算程序指纹。")
    libs = sorted((k,v) for k,v in items if k.endswith(".so"))
    check([k for k,v in libs] == ["libaccel.so", "libceleritas.so", "libcorecel.so", "libgeocel.so",
                                "liborange.so"], "运行库记录不完整。")
    return items[0][1], libs


def _conditions(p, measurement):
    cfg = measurement["config"]
    check(not st.is_long(cfg), "累计任务的每一段有独立种子，请在本次剂量报告中查看，不能并入单段对照。")
    check(measurement["version"] in (st.VERSION,"0.14.0-woodcock","0.12.0-ct")
          and measurement.get("statistics", {}).get("paired")
          and measurement["matched"] and cfg["phantom"] == "case" and cfg["engine"] == "pair"
          and not cfg["adaptive"], "请选择相同版本、固定包数、CPU 与 GPU 成对计算的人体任务。")
    version = st.read(p/"version.json")
    sources = {k:v for k,v in version["components"].items()
               if k.startswith("src/") or k in ("physics/Epics2017.cc", "physics/Epics2017.hh",
                   "CMakeLists.txt", "rect/nav/StudioCt.cmake", "rect/nav/StudioCtNav.i.hh",
                   "rect/nav/overlay.py", "rect/rect_input.py",
                   "rect/rect_input_native.py", "geometry.py", "settings.py")}
    check("src/main.cc" in sources and "physics/Epics2017.cc" in sources,
          "缺少计算程序的来源记录。")
    proofs = {a:_proof(p/a) for a in ARMS}
    check(proofs["gpu"][0] == proofs["cpu"][0], "一次任务的两个引擎使用了不同的程序。")
    spec = dict(version=measurement["version"], case=measurement["case"]["case_digest"],
                inputs={k:v for k,v in cfg.items() if k not in ("seed", "save_grid", "packets")},
                hist=measurement["statistics"]["method"], sources=sources,
                libraries={a:proofs[a][1] for a in ARMS})
    return hashlib.sha256(st.canonical(spec)).hexdigest(), proofs["gpu"][0]


def read_run(root, key):
    """Check the complete receipt, including dose, input and batch outputs."""
    p = records.folder(root/"results", key)
    m = records.verify(p, root/"cases")
    signature, binary = _conditions(p,m)
    cfg = m["config"]
    n = cfg["packets"]//paired.SIZE
    groups = len(cfg["points"])*3
    width = len(m["locations"])
    energy = {}
    for a in ARMS:
        def read_scores(filename, count):
            lines = st.columns(p / a / filename)
            check(len(lines) == count*n, "局部批次条数有误。")
            return np.array([float(q["cumulative_MeV"]) for q in lines]).reshape(n,count)
        prefix = np.column_stack((read_scores("site-blocks.csv", groups),
                                  read_scores("midpoint-blocks.csv", width-groups)))
        energy[a] = np.diff(prefix, axis=0, prepend=0.)
    return dict(key=key, data=m, signature=signature, binary=binary, energy=energy,
                receipt=st.sha(p/records.RECEIPT))


def check_runs(runs):
    check(runs and len({r["key"] for r in runs}) == len(runs), "不能重复选择同一次计算。")
    check(len({r["signature"] for r in runs}) == 1,
          "影像、球心、能谱、线程数、计算代码或运行库不同，已停止合并。")
    seeds = [r["data"]["config"]["seed"] for r in runs]
    check(len(set(seeds)) == len(runs) and
          len({r["data"]["devices"]["gpu"]["source_hash"] for r in runs}) == len(runs),
          "存在相同的随机种子或相同的光子输入，不能作为独立重复合并。")
    check(len({a["data"]["devices"]["gpu"]["photons"]//a["data"]["devices"]["gpu"]["blocks"]
               for a in runs}) == 1, "各批次的入射光子数不同。")


def _quantiles(items):
    values = [abs(x["pct"]) for x in items if x and x["pct"] is not None]
    if not values:
        return dict(valid=0,median=None,p95=None,worst=None)
    return dict(valid=len(values),median=float(np.median(values)),
                p95=float(np.quantile(values,.95,method="linear")),worst=max(values))


def pool(runs):
    check_runs(runs)
    first = runs[0]["data"]
    locations = first["locations"]
    summed = {}
    energies = {}
    for a in ARMS:
        entries=[r["data"]["devices"][a] for r in runs]
        targets=[d["gtv"] for d in entries]
        check(all(t["grams"] == targets[0]["grams"] for t in targets), "肿瘤质量不一致。")
        summed[a] = dict(blocks=sum(d["blocks"] for d in entries),
                         packets=sum(d["packets"] for d in entries),
                         photons=sum(d["photons"] for d in entries),
                         gtv=dict(grams=targets[0]["grams"],
                                  blocks_mev=[x for t in targets for x in t["blocks_mev"]]))
        energies[a] = np.vstack([r["energy"][a] for r in runs])
    stats, changes = paired.summarize(summed,locations,energies,summed["cpu"]["packets"])
    if (first.get("case") or {}).get("structures"):
        import structures
        stats["targets"] = structures.target_statistics(first["case"]["structures"], summed,
                                                        locations, energies, summed["cpu"]["packets"])
    factors = {a:st.DOSE_FACTOR * .001 / summed[a]["photons"] for a in ARMS}
    rows = []
    for j,(q,change) in enumerate(zip(locations,changes)):
        item = dict(index=j,label=q["label"],kind=q["kind"],a=q["a"],b=q["b"],difference=change)
        for a in ARMS:
            item[a] = float(energies[a][:,j].sum()) * factors[a] / q["grams"]
        rows.append(item)
    numeric=[s for s in rows if s["difference"] and s["difference"]["pct"] is not None]
    worst=max(numeric,key=lambda x:abs(x["difference"]["pct"])) if numeric else None
    return dict(jobs=len(runs),packets=summed["gpu"]["packets"],photons=summed["gpu"]["photons"],
                blocks=summed["gpu"]["blocks"], statistics=stats, locations=rows, worst=worst,
                absolute=_quantiles(changes),
                regional_absolute=[_quantiles([z["difference"] for z in rows if z["kind"] == k])
                                   for k in range(4)])


def analyze(runs):
    check_runs(runs)
    check(len(runs) >= 2, "请至少选择两次使用不同种子的完整计算。")
    runs = sorted(runs, key=lambda t:t["key"])
    original = runs[0]["data"]
    singles = []
    for run in runs:
        m = run["data"]
        result = pool([run])
        singles.append(dict(id=run["key"], seed=m["config"]["seed"], result=result,
                            digest=run["receipt"], binary=run["binary"]))
    combined = pool(runs)
    additional = pool(runs[1:])
    pick = singles[0]["result"]["worst"]
    check(pick is not None, "首轮没有可以计算相对差的位置。")
    return dict(schema=1, version=runs[0]["data"]["version"], conditions=runs[0]["signature"],
                same_binary=len({r["binary"] for r in runs})==1,
                points=len(original["config"]["points"]),spectrum=original["config"]["spectrum"],
    pitch=original["case"].get("grid_mm"), selected=pick["index"],
                singles=singles, combined=combined, independent=additional)


def compare(root, keys):
    check(len(keys)>=2 and len(set(keys))==len(keys) and
          all(isinstance(k,str) and re.fullmatch(st.RUN_ID,k) for k in keys),
          "请选择至少两份不同的运行记录。")
    return analyze([read_run(root,k) for k in keys])

def render(model):
    """Build a self-contained text report. No raw images or coordinates."""
    import display
    template=(Path(__file__).parent/"compare.html").read_text(encoding="utf8")
    check(template.count("@@DATA@@")==1, "多次计算报告模板不完整。")
    return template.replace("@@DATA@@",display.pack(model)).encode("utf8")
