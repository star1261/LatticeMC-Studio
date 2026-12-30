"""Read-only review of one or two verified, original study archives.

The session caches only the last two verified records, signatures and
read-only memory maps. It never writes an annotation into a plan or ROI.
"""
from __future__ import annotations

from collections import OrderedDict
import math
import re

import numpy as np

import calibration
import records
import review_planes
import review_regions
import settings as st
import structures
import study_job as job
import study_regions
from settings import check


def catalog(app):
    items = []
    with app.lock:
        jobs = list(app.history)
    for entry in jobs:
        cfg = entry.get("config") or {}
        if entry.get("state") != "complete" or "scoring" not in cfg or cfg.get("phantom") != "case":
            continue
        plan = cfg.get("plan") or {}
        items.append(dict(id=entry["id"], case=cfg["case_id"], name=plan.get("name", "导入球心"),
                    revision=plan.get("revision"), date=entry.get("started"), seed=cfg["seed"],
                    grid=cfg["scoring"]["grid"].get("spacing_mm", "native"), balls=len(cfg["points"]),
                    arms=list(st.modes(cfg)), flight=cfg.get("flight", "standard"), spectrum=cfg["spectrum"]))
    return dict(ok=True, studies=items)


class Study:
    def __init__(self, root, cases, cfg, signature):
        self.root = root
        self.case = records.folder(cases, cfg["case_id"], st.CASE_ID)
        self.cfg = cfg
        self.stamp = signature
        self.record = m = records.verify(root, cases)
        check(m.get("schema") == job.SCHEMA and m["config"] == cfg,
              "该任务未保存可对比的独立剂量网格。")
        self.digest = st.sha(root/records.RECEIPT)
        self.case_sha = st.sha(self.case/"case.json")
        self.spec = m["grid"]
        self.g = m["geometry"]
        self.native = tuple(self.g["shape"])
        self.center = np.array(self.g["center_mm"], dtype="f8")
        self.edges, self.axes = study_regions.cell_axes(self.spec)
        self.shape = tuple(self.spec["shape"])
        self.n = math.prod(self.shape)
        self.grams = job.array(root/job.MASS, (self.n,))
        self.dose = {arm: job.array(root/(arm+".f32"), self.shape, "<f4") for arm in st.modes(cfg)}
        self.saved_count = m["cost"]["stored_cells"]
        self.saved = (job.array(root/job.INDEX, (self.saved_count,), "<i4") if m["storage"] == "standard"
                      and self.saved_count else None)
        self.scan = (job.array(self.case/calibration.HU_FILE, self.native, "<f4")
                     if st.read(self.case/"case.json").get("calibration")
                     else job.array(self.case/"scan.i16", self.native, "<i2"))
        self.rois = {r["index"]: r for r in m["locations"] if r["role"] in ("target_union", "GTV", "OAR")}
        self.cores = [r for r in m["locations"] if r.get("kind") == "core" and r["role"] == "site"]

    def mask(self, index):
        check(type(index) is int and index in self.rois, "请选择当前病例的靶区或器官。")
        r = self.rois[index]
        file = self.case/"gtv.bits" if r["role"] == "target_union" else structures.path(self.case, r["owner"])
        return job.array(file, ((math.prod(self.native)+7)//8,), "u1")

    def ct_index(self, p):
        return tuple(int(np.clip(math.floor((x+h)/d), 0, n-1))
                     for x, h, d, n in zip(p, self.g["half_mm"], self.g["spacing_mm"], self.native))

    def describe(self, arm):
        m = self.record
        cfg = m["config"]
        dev = m["devices"][arm]
        plan = cfg.get("plan") or {}
        balls = [dict(index=r["a"], center_mm=(self.center+r["center"]).tolist(),
                      radius_mm=r["rmax_mm"], owner=r["owner"]) for r in self.cores]
        return dict(id=self.root.name, case=cfg["case_id"], digest=self.digest, arm=arm, storage=m["storage"],
                    photons=dev["photons"], max=dev["dose_max"], grid=self.spec, balls=balls,
                    plan=plan.get("name", "导入球心"), revision=plan.get("revision"),
                    seed=cfg["seed"], spectrum=cfg["spectrum"], flight=cfg.get("flight", "standard"),
                    plan_sha256=cfg.get("plan_sha256"), blocks=dev["blocks"], unit=m["units"])


def open_studies(slots):
    ref = slots[0][0]
    info = []
    for index, r in ref.rois.items():
        values = [review_regions.preset(study.rois[index], arm) for study, arm in slots]
        info.append(dict(index=index, label=r["label"], role=r["role"], owner=r.get("owner"),
                         items=values, delta=review_regions.compare(values)))
    return dict(ok=True, studies=[d.describe(a) for d, a in slots], geometry=ref.g, presets=info,
                same_grid=all(d.spec == ref.spec for d, _ in slots), case_digest=ref.case_sha)


class Review:
    """Synchronous under the server's analysis lock to bound memory and read contention."""
    def __init__(self, app, signature):
        self.app = app
        self.signature = signature
        self.cache = OrderedDict()

    def study(self, key):
        check(type(key) is str and re.fullmatch(st.RUN_ID, key), "任务编号格式错误。")
        root = self.app.completed(key)
        cfg = st.read(records.regular(root/"request.json"))
        check("scoring" in cfg and cfg.get("phantom") == "case", "请选择已完成的 CT 计分任务。")
        cfg = st.validated(cfg, self.app.cases)
        stamp = self.signature(root, self.app.cases, cfg)
        cached = self.cache.get(key)
        if cached is None or cached.stamp != stamp:
            self.cache.pop(key, None)
            if len(self.cache) >= 2:
                self.cache.popitem(last=False)
            cached = Study(root, self.app.cases, cfg, stamp)
            self.unchanged(cached)
            self.cache[key] = cached
        self.cache.move_to_end(key)
        return cached

    def unchanged(self, study):
        check(study.stamp == self.signature(study.root, self.app.cases, study.cfg),
              "读取期间任务文件发生变化，请重新打开。")

    def select(self, picks):
        check(type(picks) is list and 1 <= len(picks) <= 2, "请选择一个或两个结果。")
        slots = []
        for pick in picks:
            check(type(pick) is dict and set(pick) == {"id", "arm"} and pick["arm"] in ("gpu", "cpu"),
                  "结果选择无效。")
            data = self.study(pick["id"])
            check(pick["arm"] in data.dose, "该任务没有所选计算端。")
            if slots:
                first = slots[0][0]
                check(pick != picks[0], "请为 B 选择另一份结果或另一个计算端。")
                check(first.case == data.case and first.g == data.g and first.case_sha == data.case_sha
                      and first.rois.keys() == data.rois.keys()
                      and first.record["units"] == data.record["units"], "两份结果必须使用同一病例、坐标系和单位。")
            slots.append((data, pick["arm"]))
        return slots

    def process(self, data):
        allowed = dict(open=set(), region={"region"}, plane={"point_mm", "roi", "axis", "zoom", "view"})
        op = data.get("op")
        if op == "list":
            check(set(data) == {"op"}, "获取列表不需要其他参数。")
            return catalog(self.app)
        check(type(op) is str and op in allowed and set(data) == {"op", "picks"} | allowed[op],
              "分析请求不完整。")
        slots = self.select(data["picks"])
        if op == "open":
            result = open_studies(slots)
        elif op == "region":
            values = [review_regions.custom(r, arm, data["region"]) for r, arm in slots]
            result = dict(ok=True, region=data["region"], items=values, delta=review_regions.compare(values))
        else:
            result = review_planes.encode(slots, data)
        for study in {v[0] for v in slots}:
            self.unchanged(study)
        return result
