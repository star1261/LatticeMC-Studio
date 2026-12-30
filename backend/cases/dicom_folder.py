"""Local DICOM header discovery for one user-selected directory tree.

Attach conventional plans and doses only through explicit links to the
selected structures. No paths, instance UIDs or RT labels go to the browser.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass, field, replace
import os
from pathlib import Path
import stat
import struct
import zlib
from typing import Callable
import warnings

import pydicom
from pydicom import uid

import anatomy
import roi_picker
from settings import check

TAGS = """SOPClassUID SOPInstanceUID Modality StudyInstanceUID SeriesInstanceUID
FrameOfReferenceUID PatientID IssuerOfPatientID StudyDate SeriesNumber SeriesDescription
Rows Columns NumberOfFrames StructureSetLabel RTPlanLabel RTPlanName RTPlanDate
DoseSummationType DoseUnits DoseType RTImageLabel ReferencedRTPlanSequence
ReferencedStructureSetSequence ReferencedFrameOfReferenceSequence
StructureSetROISequence ROIContourSequence RTROIObservationsSequence""".split()

# Classify the original SOP class even for an incorrectly named .dcm file.
CLASSES = {
    uid.CTImageStorage: "CT",
    uid.EnhancedCTImageStorage: "CT",
    uid.RTStructureSetStorage: "RTSTRUCT",
    uid.RTPlanStorage: "RTPLAN",
    uid.RTIonPlanStorage: "RTPLAN",
    uid.RTDoseStorage: "RTDOSE",
    uid.RTImageStorage: "RTIMAGE",
    uid.RTBeamsTreatmentRecordStorage: "RTRECORD",
    uid.RTIonBeamsTreatmentRecordStorage: "RTRECORD",
    uid.RTBrachyTreatmentRecordStorage: "RTRECORD",
    uid.RTTreatmentSummaryRecordStorage: "RTRECORD",
    uid.SegmentationStorage: "SEG",
    uid.SpatialRegistrationStorage: "REG",
    uid.DeformableSpatialRegistrationStorage: "REG",
    uid.MRImageStorage: "MR",
    uid.PositronEmissionTomographyImageStorage: "PT",
}
PREFIX = dict(RTSTRUCT="RS", RTPLAN="RP", RTDOSE="RD", RTIMAGE="RI", RTRECORD="记录")
ORDER = ["CT", *PREFIX]
PLANS = {uid.RTPlanStorage, uid.RTIonPlanStorage}


def _text(ds, name):
    return str(ds.get(name) or "").strip()


def _caption(*parts):
    return " · ".join(" ".join(s.split())[:54] for s in parts if s)


def _regular(info):
    return stat.S_ISREG(info.st_mode) and not (
        getattr(info, "st_file_attributes", 0) & stat.FILE_ATTRIBUTE_REPARSE_POINT)


@dataclass(frozen=True)
class FileMark:
    path: Path = field(repr=False)
    stamp: tuple

    @staticmethod
    def read(path):
        info = path.stat(follow_symlinks=False)
        check(_regular(info), "文件不再是本机普通文件，请重新扫描。")
        return FileMark(path, (info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns))


@dataclass(frozen=True)
class Attachment:
    key: str
    file: FileMark = field(repr=False)
    instance: str = field(repr=False)
    parent: str = field(repr=False)


@dataclass(frozen=True)
class Choice:
    root: Path = field(repr=False)
    images: tuple[FileMark, ...] = field(repr=False)
    structure: FileMark | None = field(repr=False)
    entries: tuple[roi_picker.Entry, ...] = field(repr=False)
    ct: str
    rs: str
    title: str
    attachments: tuple[Attachment, ...] = field(default=(), repr=False)

    def verify(self):
        for file in (*self.images, self.structure, *(a.file for a in self.attachments)):
            if file is None:
                continue
            path = file.path
            check(path.is_relative_to(self.root) and path.resolve(strict=True) == path
                  and FileMark.read(path) == file, "所选文件在扫描后发生变化，请重新扫描。")

    def suggested_primary(self):
        return roi_picker.suggest(self.entries)[0]


@dataclass(frozen=True)
class Row:
    key: str
    kind: str
    caption: str
    links: tuple[str, ...]
    status: str
    issue: bool = False


@dataclass
class Inventory:
    rows: list[Row] = field(default_factory=list)
    choices: list[Choice] = field(default_factory=list)
    counts: Counter = field(default_factory=Counter)
    skipped: int = 0
    unreadable: int = 0
    duplicates: int = 0
    conflicts: int = 0

    def summary(self):
        counts = Counter(r.kind for r in self.rows)
        parts = []
        for kind, n in counts.items():
            if kind == "CT":
                parts.append(f"CT {n} 组 / {self.counts[kind]} 张")
            else:
                parts.append(f"{kind} {self.counts[kind]}")
        return "    ".join(parts) or "未识别到 DICOM 影像或放疗对象"

    def notes(self):
        items = []
        if self.skipped:
            items.append(f"跳过普通文件或链接 {self.skipped} 项")
        if self.unreadable:
            items.append(f"读取失败 {self.unreadable} 项")
        if self.duplicates:
            items.append(f"相同副本 {self.duplicates} 份已合并")
        if self.conflicts:
            items.append(f"同一标识内容冲突 {self.conflicts} 处")
        return "，".join(items)


def _scan_tree(root, inventory, cancelled):
    # Do not follow symlinks, junctions or paths listed in DICOMDIR.
    todo = [root]
    while todo:
        folder = todo.pop()
        if cancelled():
            raise InterruptedError()
        try:
            with os.scandir(folder) as scan:
                entries = sorted(scan, key=lambda e: e.name.casefold())
        except OSError:
            inventory.unreadable += 1
            continue
        for item in entries:
            if cancelled():
                raise InterruptedError()
            try:
                info = item.stat(follow_symlinks=False)
                if item.is_symlink() or getattr(info, "st_file_attributes", 0) & stat.FILE_ATTRIBUTE_REPARSE_POINT:
                    inventory.skipped += 1
                elif stat.S_ISDIR(info.st_mode):
                    todo.append(Path(item.path))
                elif _regular(info):
                    yield Path(item.path)
            except OSError:
                inventory.unreadable += 1


@dataclass
class _Object:
    file: FileMark
    ds: pydicom.dataset.Dataset = field(repr=False)
    kind: str
    instance: str = field(repr=False)
    issue: str = ""


def _object(path):
    mark = FileMark.read(path)
    ds = pydicom.dcmread(path, stop_before_pixels=True, specific_tags=TAGS)
    sop, instance = _text(ds, "SOPClassUID"), _text(ds, "SOPInstanceUID")
    mod = _text(ds, "Modality").upper()
    if not (sop or mod):
        return None
    kind = CLASSES.get(sop, mod or "DICOM")
    if not kind.isascii() or not kind.isalnum() or len(kind) > 16:
        kind = "DICOM"
    issue = ""
    if not instance or not sop:
        issue = "缺少实例标识"
    elif kind in ORDER and (sop not in CLASSES or mod != kind):
        issue = "类型与标识不一致或暂不支持"
    elif kind == "CT" and (sop != uid.CTImageStorage or int(ds.get("NumberOfFrames", 1)) != 1):
        issue = "仅支持经典单帧 CT"
    elif any(_text(ds.file_meta, key) not in ("", value) for key, value in (
            ("MediaStorageSOPClassUID", sop), ("MediaStorageSOPInstanceUID", instance))):
        issue = "文件头与实例标识冲突"
    return _Object(mark, ds, kind, instance, issue)


def _compatible(a, b):
    for key in ("PatientID", "IssuerOfPatientID", "FrameOfReferenceUID"):
        left, right = _text(a, key), _text(b, key)
        if left and right and left != right:
            return False
    return True


def _series_issue(items):
    first = items[0].ds
    for item in items:
        if item.issue:
            return item.issue
    if not 3 <= len(items) <= 6000:
        return "切片不足或超过 6000 张"
    for tag in ("SeriesInstanceUID", "StudyInstanceUID", "FrameOfReferenceUID", "Rows", "Columns"):
        if not _text(first, tag) or any(_text(obj.ds, tag) != _text(first, tag) for obj in items):
            return "序列、检查、坐标系或尺寸不一致"
    for tag in ("PatientID", "IssuerOfPatientID"):
        if len({_text(o.ds, tag) for o in items if _text(o.ds, tag)}) > 1:
            return "序列中含不同身份标识"
    return ""


def _series_references(ds):
    for frame in ds.get("ReferencedFrameOfReferenceSequence", []):
        for study in frame.get("RTReferencedStudySequence", []):
            for series in study.get("RTReferencedSeriesSequence", []):
                yield (_text(frame, "FrameOfReferenceUID"), _text(series, "SeriesInstanceUID"),
                       series.get("ContourImageSequence", []))


def _image_ok(ref, instances):
    return (_text(ref, "ReferencedSOPClassUID") == uid.CTImageStorage and
            _text(ref, "ReferencedSOPInstanceUID") in instances)


def _entries(ds, frame, instances):
    # A single structure set can describe multiple frames or image series.
    definitions = {int(item.ROINumber): item for item in ds.get("StructureSetROISequence", [])}
    contours = {int(group.ReferencedROINumber): group for group in ds.get("ROIContourSequence", [])}
    for entry in roi_picker.catalogue(ds):
        issue = entry.issue
        if not issue and _text(definitions[entry.number], "ReferencedFrameOfReferenceUID") != frame:
            issue = "不属于此坐标系"
        if not issue:
            for polygon in contours[entry.number].ContourSequence:
                if not _image_ok(polygon.ContourImageSequence[0], instances):
                    issue = "未引用此序列切片"
                    break
        yield replace(entry, issue=issue)

def _ct_title(items):
    ds = items[0].ds
    size = " × ".join(_text(ds, name) for name in ("Columns", "Rows"))
    number = _text(ds, "SeriesNumber")
    return _caption(f"{len(items)} 张", size if size.strip(" ×") else "",
                    "序列 "+number if number else "", _text(ds, "SeriesDescription"))


def _rs_title(ds):
    return _caption(_text(ds, "StructureSetLabel"), f"{len(ds.get('StructureSetROISequence', []))} 个轮廓")


def _match(root, code, item, series, result):
    ds = item.ds
    title = _rs_title(ds)
    refs = list(_series_references(ds))
    links, errors = [], []
    for frame, series_id, images in refs:
        if not series_id or series_id not in series:
            errors.append("缺少引用的 CT")
            continue
        key, items, problem = series[series_id]
        first = items[0].ds
        if problem:
            errors.append("引用的 CT 不可用")
            continue
        if frame != _text(first, "FrameOfReferenceUID") or not all(_compatible(ds, o.ds) for o in items):
            errors.append("身份或坐标系冲突")
            continue
        if sum(1 for f, s, _ in refs if (f, s) == (frame, series_id)) != 1:
            errors.append("序列引用不唯一")
            continue
        instances = {o.instance for o in items}
        if any(not _image_ok(ref, instances) for ref in images):
            errors.append("缺少原图或切片引用不符")
            continue
        entries = tuple(_entries(ds, frame, instances))
        if not any(not entry.issue for entry in entries):
            errors.append("无引用此 CT 的可选闭合轮廓")
            continue
        links.append(key)
        label = f"{key}  {_ct_title(items)}    +    {code}  {title}"
        if _text(first, "StudyDate"):
            label += "    "+_text(first, "StudyDate")
        result.choices.append(Choice(root, tuple(o.file for o in items), item.file,
                                     entries, key, code, label))
    status = "可选" if links else "未找到明确序列引用"
    if errors:
        status = ("部分匹配，" if links else "") + errors[0]
    return Row(code, "RTSTRUCT", title, tuple(links), status, not links or bool(errors))


def _object_title(obj):
    ds = obj.ds
    if obj.kind == "RTPLAN":
        return _caption("离子计划" if ds.SOPClassUID == uid.RTIonPlanStorage else "放疗计划",
                        _text(ds, "RTPlanLabel") or _text(ds, "RTPlanName"), _text(ds, "RTPlanDate"))
    if obj.kind == "RTDOSE":
        frames = _text(ds, "NumberOfFrames")
        return _caption(_text(ds, "DoseSummationType"), _text(ds, "DoseType"),
                        _text(ds, "DoseUnits"), frames+" 层" if frames else "") or "放疗剂量"
    return _text(ds, "RTImageLabel") or _text(ds, "SeriesDescription")[:72] or obj.kind


def _linked(code, obj, lookup):
    links, errors = [], []
    # A related plan is not a substitute for a plan's own structure-set reference.
    fields = [("ReferencedStructureSetSequence", {uid.RTStructureSetStorage})]
    if obj.kind != "RTPLAN":
        fields.append(("ReferencedRTPlanSequence", PLANS))
    for tag, classes in fields:
        refs = obj.ds.get(tag, [])
        if tag == "ReferencedStructureSetSequence" and len(refs) > 1:
            errors.append("结构集引用不唯一")
            continue
        for ref in refs:
            found = lookup.get(_text(ref, "ReferencedSOPInstanceUID"))
            if not found:
                errors.append("引用对象缺失或冲突")
                continue
            target, parent = found
            sop = _text(parent.ds, "SOPClassUID")
            if sop not in classes or _text(ref, "ReferencedSOPClassUID") not in ("", sop):
                errors.append("引用类型不符")
            elif not _compatible(obj.ds, parent.ds):
                errors.append("身份或坐标系冲突")
            else:
                links.append(target)
    status = "仅识别"
    if errors:
        status = errors[0]
    elif not links and obj.kind in ("RTPLAN", "RTDOSE"):
        status = "无直接引用"
    return Row(code, obj.kind, _object_title(obj), tuple(dict.fromkeys(links)), status, bool(errors))


def discover(folder: Path, *, progress: Callable[[int], None] = lambda _: None,
             cancelled: Callable[[], bool] = lambda: False) -> Inventory:
    """Group by series and follow explicit references. Never pick by name, date or size."""
    root = folder.resolve(strict=True)
    check(root.is_dir() and (os.name != "nt" or len(root.drive) == 2),
          "请选择本机病例文件夹。")
    inventory = Inventory()
    objects, by_instance = [], {}
    with warnings.catch_warnings():
        # Do not include raw DICOM values or file names in a picker log.
        warnings.simplefilter("ignore", UserWarning)
        for i, path in enumerate(_scan_tree(root, inventory, cancelled), 1):
            if i == 1 or i % 50 == 0:
                progress(i)
            try:
                obj = _object(path)
                if obj is None:
                    inventory.skipped += 1
                    continue
                other = by_instance.get(obj.instance)
                if other and obj.instance:
                    if (other.file.stamp[2] == obj.file.stamp[2] and
                            anatomy.digest_file(other.file.path) == anatomy.digest_file(path)):
                        inventory.duplicates += 1
                        continue
                    other.issue = obj.issue = "同一实例标识存在冲突"
                    inventory.conflicts += 1
                if obj.instance:
                    by_instance[obj.instance] = obj
                inventory.counts[obj.kind] += 1
                objects.append(obj)
            except pydicom.errors.InvalidDicomError:
                if path.suffix.lower() in (".dcm", ".ima", ".dicom"):
                    inventory.unreadable += 1
                else:
                    inventory.skipped += 1
            except (OSError, ValueError, KeyError, TypeError, IndexError, AttributeError, EOFError,
                    OverflowError, NotImplementedError, struct.error, zlib.error):
                inventory.unreadable += 1
        _inventory(root, objects, inventory, cancelled)
    return inventory


def _inventory(root, objects, result, cancelled):
    grouped, other = defaultdict(list), []
    for obj in objects:
        if obj.kind == "CT":
            grouped[_text(obj.ds, "SeriesInstanceUID")].append(obj)
        else:
            other.append(obj)
    series = {}
    for number, (key, items) in enumerate(grouped.items(), 1):
        name, problem = f"CT {number:02d}", _series_issue(items)
        series[key] = name, items, problem
        result.rows.append(Row(name, "CT", _ct_title(items), (), problem or "已识别", bool(problem)))
    other.sort(key=lambda o: (ORDER.index(o.kind) if o.kind in ORDER else len(ORDER), o.kind))
    numbered, lookup, counts = [], {}, Counter()
    for obj in other:
        counts[obj.kind] += 1
        name = f"{PREFIX.get(obj.kind, obj.kind)} {counts[obj.kind]:02d}"
        numbered.append((name, obj))
        if obj.instance and not obj.issue:
            lookup[obj.instance] = (name, obj)
    for name, obj in numbered:
        if cancelled():
            raise InterruptedError()
        start = len(result.choices)
        try:
            if obj.issue:
                row = Row(name, obj.kind, "", (), obj.issue, True)
            elif obj.kind == "RTSTRUCT":
                row = _match(root, name, obj, series, result)
            else:
                row = _linked(name, obj, lookup)
        except (ValueError, KeyError, TypeError, IndexError, AttributeError, OverflowError):
            del result.choices[start:]
            row = Row(name, obj.kind, "", (), "无法解析引用或轮廓", True)
        result.rows.append(row)
    _attachments(result, numbered, series)
    paired = {choice.ct for choice in result.choices}
    # Do not mask a missing reference, duplicate conflict or failed pairing
    # by turning a broken RTSTRUCT import into a different type of case.
    if not result.counts["RTSTRUCT"]:
        for name, items, problem in series.values():
            if not problem:
                result.choices.append(Choice(root, tuple(o.file for o in items), None,
                                             (), name, "", f"{name}  {_ct_title(items)} · 仅浏览"))
    result.rows = [replace(r, status="可配对" if r.key in paired else "无匹配结构集")
                   if r.kind == "CT" and not r.issue else r for r in result.rows]


def _attachments(result, numbered, series):
    """Require an exact RS <- RP <- RD chain, even if an RD also names an RS."""
    rows = {r.key: r for r in result.rows}
    objects = dict(numbered)
    cts = {name: items for name, items, _ in series.values()}
    included = set()
    for i, choice in enumerate(result.choices):
        selected = objects[choice.rs]
        images = cts[choice.ct]
        frame = _text(images[0].ds, "FrameOfReferenceUID")
        plans, files = {}, []
        for key, obj in numbered:
            row = rows[key]
            if obj.kind not in ("RTPLAN", "RTDOSE") or row.issue:
                continue
            if obj.kind == "RTPLAN":
                if row.links != (choice.rs,) or obj.ds.SOPClassUID != uid.RTPlanStorage:
                    continue
                parent = selected
            else:
                refs = obj.ds.get("ReferencedRTPlanSequence", [])
                if len(refs) != 1:
                    continue
                parent = plans.get(_text(refs[0], "ReferencedSOPInstanceUID"))
                if not parent or any(k.startswith("RS ") and k != choice.rs for k in row.links):
                    continue
            if (_text(obj.ds, "FrameOfReferenceUID") != frame or not _compatible(selected.ds, obj.ds)
                    or any(not _compatible(it.ds, obj.ds) for it in images)):
                rows[key] = replace(row, issue=True, status="身份或坐标系不匹配")
                continue
            if obj.kind == "RTPLAN":
                plans[obj.instance] = obj
            files.append(Attachment(key, obj.file, obj.instance, parent.instance))
            included.add(key)
        result.choices[i] = replace(choice, attachments=tuple(files))
    result.rows = [replace(r, status="随配对校验", issue=False) if r.key in included else rows[r.key]
                   for r in result.rows]
