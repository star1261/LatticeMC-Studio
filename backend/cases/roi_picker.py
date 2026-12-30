"""Local RTSTRUCT selection. CT geometry and polygon checks still run at import."""
from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass
import re
import unicodedata
import warnings

import numpy as np
import pydicom
from pydicom.uid import RTStructureSetStorage

import anatomy
import structures
from settings import check

TAGS = ["Modality", "SOPClassUID", "StructureSetROISequence", "ROIContourSequence",
        "RTROIObservationsSequence"]
PRIMARY, TARGET, ORGAN, NONE = "主靶区", "其他靶区", "器官", "未选择"


@dataclass(frozen=True)
class Entry:
    name: str
    number: int
    kind: str
    contours: int
    issue: str = ""
    inner_hint: bool = False


# Prefer the existing GTV workflow, then a planning target if there is no
# gross target. Ranking only sets the initial order of the editable form.
TARGET_ORDER = ("GTV", "PTV", "CTV", "ITV")
_TARGET = re.compile(
    r"(?P<prefix>[PI]?GTV|P?CTV|PTV|ITV)"
    r"(?:[ _.-]*(?:BOOST|HIGH|LOW|HR|IR|LR|NX|ND|LN|[A-Z]|原发|淋巴结))?"
    r"(?:[ _.-]*\d+(?:\.\d+)?(?:GY|CGY)?)?(?:[ _.-]+[LR左右])?",
    re.ASCII)
_TARGET_CN = {"大体肿瘤靶区":"GTV", "肿瘤靶区":"GTV", "靶区":"GTV",
              "计划靶区":"PTV", "临床靶区":"CTV", "内靶区":"ITV"}
_ORGANS = frozenset("""
BODY EXTERNAL SKIN PATIENT HEART LUNG LUNGS LIVER KIDNEY KIDNEYS SPLEEN PANCREAS
STOMACH ESOPHAGUS OESOPHAGUS TRACHEA BRONCHUS BRONCHI THYROID AORTA BREAST
BLADDER RECTUM BOWEL BOWELBAG BOWELALT SMALLBOWEL LARGEBOWEL DUODENUM COLON SIGMOID
SMALLINTESTINE LARGEINTESTINE INTESTINE FEMUR FEMORALHEAD FEMURHEAD BONE BONEMARROW
PELVIS PELVICBONE SACRUM PROSTATE UTERUS VAGINA OVARY PENILEBULB TESTIS CAUDAEQUINA
SPINALCANAL SPINALCORD CORD BRAIN BRAINSTEM PAROTID SUBMANDIBULAR ORALCAVITY
LARYNX PHARYNX MANDIBLE COCHLEA CHIASM OPTICCHIASM OPTICNERVE LENS EYE RETINA
体表 身体 皮肤 心 心脏 肺 双肺 全肺 肝 肝脏 肾 肾脏 双肾 脾 胰腺 胃 食管 食道 气管 甲状腺
膀胱 直肠 肠袋 肠管 小肠 大肠 结肠 乙状结肠 十二指肠 股骨 股骨头 骨 骨髓 骨盆 骶骨
前列腺 子宫 阴道 卵巢 脊髓 椎管 马尾 脑 全脑 脑干 腮腺 颌下腺 口腔 喉 下颌骨 耳蜗 视交叉 视神经 晶状体 眼球
""".split())
_AUX = re.compile(r"RING|SHELL|AVOID|DOSE|BOLUS|COUCH|SUPPORT|OPTIM|PRV|辅助|外扩|剂量|[+%]"
                  r"|(?:^|[ _.-])(?:OPT|TEMP|EVAL|MINUS|SUB|COPY|EXPAND)(?:$|[ _.-])"
                  r"|\d\s*MM\b|(?:GTV|CTV|PTV|ITV)\s*-\s*(?:GTV|CTV|PTV|ITV)")


def suggested_kind(entry):
    """Classify usable contours locally. Never rename the original ROI."""
    if entry.issue:
        return ""
    kind = entry.kind.strip().upper()
    name = unicodedata.normalize("NFKC", entry.name).strip().upper()
    if _AUX.search(name) or kind not in (*TARGET_ORDER, "OAR", "ORGAN", "EXTERNAL", "", "NONE", "UNKNOWN"):
        return ""
    compact = re.sub(r"[\s_.-]", "", name)
    target = _TARGET.fullmatch(name)
    by_name = (target["prefix"][-3:] if target else
               _TARGET_CN.get(re.sub(r"\d+$", "", compact), ""))
    organ = any(s in _ORGANS for s in (compact, re.sub(r"^(?:LEFT|RIGHT|[LR左右])", "", compact),
                                       re.sub(r"(?:LEFT|RIGHT|[LR左右])$", "", compact)))
    if kind in TARGET_ORDER:
        return "" if organ else kind
    if kind in ("OAR", "ORGAN", "EXTERNAL"):
        return "" if by_name else "OAR"
    return by_name or ("OAR" if organ else "")


def suggest(entries):
    """Preselect all recognized ROIs. Compare normalized names, return exact labels."""
    targets, organs, by_label = [], [], []
    for entry in entries:
        kind = suggested_kind(entry)
        if kind in TARGET_ORDER:
            targets.append((kind, entry.name))
        elif kind == "OAR":
            organs.append(entry.name)
        elif not entry.issue and entry.kind.strip().upper() == "ORGAN":
            # Some anonymized exports type every contour as ORGAN. Limit this
            # fallback to exact labels and never override a typed target.
            label = unicodedata.normalize("NFKC", entry.name).strip().upper()
            if label in TARGET_ORDER:
                by_label.append((label, entry.name))
    if not targets:
        targets = by_label
    primary = ""
    if targets:
        _, primary = min(targets, key=lambda t: (TARGET_ORDER.index(t[0]), t[1].upper() != t[0]))
    return primary, [n for _, n in targets if n != primary], organs


def _inner_hint(contours):
    """Flag candidate counter-wound loops before import, without decoding CT pixels."""
    if contours[0].ContourGeometricType != "CLOSED_PLANAR":
        return False
    by_image = defaultdict(list)
    for c in contours:
        key = c.ContourImageSequence[0].get("ReferencedSOPInstanceUID")
        if key:
            by_image[key].append(c)
    for paths in by_image.values():
        if len(paths) < 2:
            continue
        try:
            signs = {np.sign(anatomy.signed_area2(np.asarray(p.ContourData, dtype=float).reshape(-1,3)))
                     for p in paths}
        except (TypeError, ValueError, IndexError, AttributeError):
            continue  # The importer validates the actual coordinates.
        if {-1, 1} <= signs:
            return True
    return False


def catalogue(ds):
    check(ds.get("Modality") == "RTSTRUCT" and ds.get("SOPClassUID") == RTStructureSetStorage,
          "请选择放疗结构集文件。")
    entries = [(str(e.get("ROIName", "")).strip(), int(e.ROINumber))
               for e in ds.get("StructureSetROISequence", [])]
    check(entries, "结构集中没有可列出的轮廓。")
    labels = Counter(n.upper() for n, _ in entries)
    numbers = Counter(i for _, i in entries)
    contours, kinds = defaultdict(list), defaultdict(set)
    for group in ds.get("ROIContourSequence", []):
        contours[int(group.ReferencedROINumber)].append(group.get("ContourSequence", []))
    for item in ds.get("RTROIObservationsSequence", []):
        kind = str(item.get("RTROIInterpretedType", "")).strip()
        if kind and kind.isprintable() and "ReferencedROINumber" in item:
            kinds[int(item.ReferencedROINumber)].add(kind)
    result = []
    for name, number in entries:
        groups = contours[number]
        count = sum(map(len, groups))
        issue = ""
        if not name or not name.isprintable() or len(name) > 64 or len(structures.names(name)) != 1:
            issue = "名称无效"
        elif ";" in name or "；" in name:
            issue = "名称含分隔符"
        elif labels[name.upper()] > 1 or numbers[number] > 1:
            issue = "名称或编号重复"
        elif count < 2 or len(groups) != 1:
            issue = "轮廓不足或重复"
        elif (len({c.get("ContourGeometricType") for c in groups[0]}) != 1 or
              groups[0][0].get("ContourGeometricType") not in ("CLOSED_PLANAR", "CLOSEDPLANAR_XOR")):
            issue = "非单一闭合轮廓"
        elif any(len(c.get("ContourImageSequence", [])) != 1 for c in groups[0]):
            issue = "缺少唯一影像引用"
        result.append(Entry(name if name.isprintable() else "", number, " / ".join(sorted(kinds[number])),
                            count, issue, not issue and _inner_hint(groups[0])))
    return result


def discover(*, file=None, folder=None):
    """Only inspect metadata in the explicitly selected file or flat folder."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        if file is None:
            candidates = []
            for path in anatomy.path_list(folder):
                header = pydicom.dcmread(path, stop_before_pixels=True, specific_tags=["Modality"])
                if header.get("Modality") == "RTSTRUCT":
                    candidates.append(path)
            check(candidates, "未发现结构集，请在轮廓来源中选择结构集文件。")
            check(len(candidates) == 1, "发现多份结构集，请在轮廓来源中指定其中一份。")
            file = candidates[0]
        return catalogue(pydicom.dcmread(file, stop_before_pixels=True, specific_tags=TAGS))


class Roles:
    """Preserve the operator's target order even while filtering or changing primary."""
    def __init__(self, entries, primary, targets, organs):
        self.entries = entries
        self.roles = {}
        allowed = {e.name.upper(): i for i, e in enumerate(entries) if not e.issue}
        for role, labels in ((PRIMARY, [primary]), (TARGET, targets), (ORGAN, organs)):
            for key in labels:
                i = allowed.get(key.strip().upper())
                if i is not None:
                    self.roles.setdefault(i, role)

    def assign(self, indices, role):
        check(role in (PRIMARY, TARGET, ORGAN, NONE) and indices, "请先选择轮廓。")
        check(role != PRIMARY or len(indices) == 1, "请只选择一个主靶区。")
        check(all(type(i) is int and 0 <= i < len(self.entries) and not self.entries[i].issue
                  for i in indices), "所选轮廓中含不可用项，请查看状态列。")
        if role == PRIMARY:
            for key, old in self.roles.items():
                if old == PRIMARY:
                    self.roles[key] = TARGET
        for i in indices:
            if role == NONE:
                self.roles.pop(i, None)
            else:
                self.roles[i] = role

    def names(self, role):
        return [self.entries[i].name for i, value in self.roles.items() if value == role]

    def output(self):
        primary, targets, organs = (self.names(r) for r in (PRIMARY, TARGET, ORGAN))
        check(len(primary) == 1, "请指定一个主靶区。")
        structures.selection(primary[0], targets, organs)
        return primary[0], targets, organs


class Dialog:
    """Modal native picker. No DICOM paths, metadata or images sent to the browser."""
    def __init__(self, parent, roles, apply):
        import tkinter as tk
        from tkinter import ttk
        self.roles, self.apply = roles, apply
        top = self.top = tk.Toplevel(parent)
        top.title("选择靶区与器官")
        top.transient(parent)
        top.minsize(660, 435)
        top.columnconfigure(0, weight=1)
        top.rowconfigure(0, weight=1)
        page = ttk.Frame(top, padding=(18, 15))
        page.grid(row=0, column=0, sticky="nsew")
        page.columnconfigure(0, weight=1)
        page.rowconfigure(2, weight=1)
        ttk.Label(page, text="核对靶区与器官", font=("Microsoft YaHei UI", 13, "bold")).grid(
            row=0, column=0, sticky="w")
        line = ttk.Frame(page)
        line.grid(row=1, column=0, sticky="ew", pady=(8, 8))
        ttk.Label(line, text="筛选").pack(side="left")
        self.query = tk.StringVar()
        search = ttk.Entry(line, textvariable=self.query, width=23)
        search.pack(side="left", padx=(8, 14))
        ttk.Label(line, text="按名称或 DICOM 类型筛选，按 Ctrl 或 Shift 可多选。").pack(side="left")
        frame = ttk.Frame(page)
        frame.grid(row=2, column=0, sticky="nsew")
        frame.columnconfigure(0, weight=1)
        frame.rowconfigure(0, weight=1)
        cols = [("name", "轮廓名称", 207), ("num", "编号", 56), ("kind", "DICOM 类型", 118),
                ("count", "轮廓数", 67), ("role", "用途或状态", 158)]
        self.tree = tree = ttk.Treeview(frame, show="headings", columns=[s[0] for s in cols],
                                       height=12, selectmode="extended")
        tree.grid(row=0, column=0, sticky="nsew")
        for key, label, width in cols:
            tree.heading(key, text=label, anchor="w")
            tree.column(key, width=width, minwidth=38, stretch=key in ("name", "role"))
        for tag, color in [(PRIMARY, "#007064"), (TARGET, "#007064"), (ORGAN, "#2257a1"),
                           ("blocked", "#865f4b")]:
            tree.tag_configure(tag, foreground=color)
        scrollbar = ttk.Scrollbar(frame, orient="vertical", command=tree.yview)
        scrollbar.grid(row=0, column=1, sticky="ns")
        tree.configure(yscrollcommand=scrollbar.set)
        ops = ttk.Frame(page)
        ops.grid(row=3, column=0, sticky="w", pady=(8, 5))
        for label, role in [("设为主靶区", PRIMARY), ("设为其他靶区", TARGET),
                            ("设为器官", ORGAN), ("取消选择", NONE)]:
            ttk.Button(ops, text=label, command=lambda key=role: self.assign(key)).pack(side="left", padx=(0, 6))
        self.status = tk.StringVar()
        ttk.Label(page, textvariable=self.status, wraplength=600, foreground="#145457").grid(
            row=4, column=0, sticky="w", pady=(4, 3))
        ttk.Label(page, text="更换主靶区时，原主靶区转为其他靶区。未选择的轮廓不参与统计。器官按勾画区域统计。",
                  wraplength=611, foreground="#52687c").grid(row=5, column=0, sticky="w")
        actions = ttk.Frame(page)
        actions.grid(row=6, column=0, sticky="e", pady=(12, 0))
        ttk.Button(actions, text="恢复自动识别", command=self.automatic).pack(side="left", padx=8)
        ttk.Button(actions, text="取消", command=top.destroy).pack(side="left", padx=8)
        ttk.Button(actions, text="应用到导入表单", style="Action.TButton", command=self.accept).pack(side="left")
        self.query.trace_add("write", lambda *_: self.refresh())
        top.bind("<Escape>", lambda _: top.destroy())
        self.refresh()
        top.grab_set()
        search.focus_set()

    def automatic(self):
        entries = self.roles.entries
        self.roles = Roles(entries, *suggest(entries))
        self.query.set("")

    def refresh(self):
        q = self.query.get().strip().casefold()
        tree, roles = self.tree, self.roles
        selected, offset = tree.selection(), tree.yview()[0]
        tree.delete(*tree.get_children())
        for i, entry in enumerate(roles.entries):
            if q and q not in (entry.name+" "+entry.kind).casefold():
                continue
            role = roles.roles.get(i, NONE)
            tree.insert("", "end", iid=str(i), values=(entry.name or "—", entry.number, entry.kind or "—",
                        entry.contours, entry.issue or role), tags=("blocked" if entry.issue else role,))
        tree.selection_set([i for i in selected if tree.exists(i)])
        tree.yview_moveto(offset)
        primary = roles.names(PRIMARY)
        self.status.set(f"显示 {len(tree.get_children())} / {len(roles.entries)} 项　"
                        f"主靶区 {primary[0] if primary else '待选择'}　其他靶区 {len(roles.names(TARGET))} 个　"
                        f"器官 {len(roles.names(ORGAN))} 个")

    def assign(self, role):
        try:
            self.roles.assign([int(i) for i in self.tree.selection()], role)
            self.refresh()
        except ValueError as exc:
            self.status.set(str(exc))

    def accept(self):
        try:
            output = self.roles.output()
        except ValueError as exc:
            self.status.set(str(exc))
            return
        self.apply(*output)
        self.top.destroy()
