"""Content-addressed hospital data, separate from immutable case inputs and jobs."""
from __future__ import annotations

import hashlib
import json
import os
import re
import struct
import warnings
import zlib

import pydicom
from pydicom import uid

import dicom_folder as folder
import records
import rt_dose
import rt_plan
import rt_scope
import settings as st

check = st.check
HASH = r"[a-f0-9]{64}"
_INVALID = (ValueError, KeyError, TypeError, IndexError, AttributeError, OverflowError,
            NotImplementedError, EOFError, struct.error, zlib.error, RuntimeError,
            pydicom.errors.InvalidDicomError)


def _digest(data):
    return hashlib.sha256(data).hexdigest()


def _reference(ds, name, parent, expected):
    refs = ds.get(name, [])
    check(len(refs) == 1 and refs[0].ReferencedSOPInstanceUID == parent
          and refs[0].ReferencedSOPClassUID == expected, "放疗引用不完整。")


def _read(item, ct, rs, is_plan):
    check(item.file.stamp[2] <= (64 if is_plan else 272)*1024**2, "文件超出本机读取限制。")
    ds = pydicom.dcmread(item.file.path, stop_before_pixels=is_plan)
    check(ds.SOPInstanceUID == item.instance and ds.FrameOfReferenceUID == ct.FrameOfReferenceUID
          and folder._compatible(ds, ct) and folder._compatible(ds, rs),
          "放疗对象的身份或坐标系不符。")
    if is_plan or ds.get("ReferencedStructureSetSequence"):
        _reference(ds, "ReferencedStructureSetSequence", rs.SOPInstanceUID, uid.RTStructureSetStorage)
    if not is_plan:
        _reference(ds, "ReferencedRTPlanSequence", item.parent, uid.RTPlanStorage)
    return ds


def _content(directory, suffix, data):
    sha = _digest(data)
    # Keep Win32 paths short. Always verify the full digest, including on reuse.
    path = directory / (sha[:20]+suffix)
    if not path.exists():
        with path.open("xb") as stream:
            stream.write(data)
    else:
        check(st.sha(path) == sha, "放疗数据文件标识冲突。")
    return sha


def stage(selection, temp):
    """A failed optional object must not disable an otherwise usable CT."""
    if selection is None or not selection.attachments:
        return None
    selection.verify()
    objects = sorted(selection.attachments, key=lambda a: (a.key[:2] != "RP", a.instance))
    check(len(objects) <= 256, "关联对象数量过多，请缩小所选目录。")
    temp.mkdir()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        ct = pydicom.dcmread(selection.images[0].path, stop_before_pixels=True,
                             specific_tags=[*folder.TAGS, "PatientPosition"])
        rs = pydicom.dcmread(selection.structure.path, stop_before_pixels=True,
                             specific_tags=folder.TAGS[:9])
        chain = _digest(st.canonical([str(ct.FrameOfReferenceUID), str(ct.SeriesInstanceUID),
                                      str(rs.SOPInstanceUID), st.sha(selection.structure.path)]))
        plans, indexes = {}, {}
        for item in objects:
            if item.key.startswith("RP "):
                row = plans[item.instance] = dict(doses=[], source=st.sha(item.file.path))
                try:
                    plan_ds = _read(item, ct, rs, True)
                    data = rt_plan.parse(plan_ds, ct_position=ct.get("PatientPosition"))
                    encoded = json.dumps(data, allow_nan=False, ensure_ascii=False,
                                         sort_keys=True, separators=(",", ":")).encode("utf-8")
                    check(len(encoded) <= 64*1024**2, "计划控制点超出容量。")
                except _INVALID:
                    row["issue"] = "射束或控制点资料不完整，无法回放。"
                    continue
                indexes[item.instance] = rt_scope.index(plan_ds, data)
                row.update(sha=_content(temp, ".json", encoded), geometry_version=3, reference_version=1,
                           beams=len(data["beams"]),
                           controls=sum(len(b["frames"]) for b in data["beams"]))
            else:
                check(item.parent in plans, "参考剂量缺少匹配计划。")
                row = plans[item.parent]
                try:
                    dose_ds = _read(item, ct, rs, False)
                    info, raw = rt_dose.decode(dose_ds)
                    info["reference"] = rt_scope.describe(dose_ds, indexes.get(item.parent))
                except _INVALID:
                    row["skipped"] = row.get("skipped", 0)+1
                    continue
                sha = _content(temp, ".bin", memoryview(raw).cast("B"))
                row["doses"].append(dict(info, sha=sha, source=st.sha(item.file.path)))
                del raw, dose_ds
    selection.verify()
    return temp, dict(schema=1, chain=chain, plans=list(plans.values()))


def _root(case, *, create=False):
    base = case/"hospital"
    if create:
        base.mkdir(exist_ok=True)
    check(not base.is_symlink() and base.is_dir() and base.resolve().parent == case.resolve(),
          "医院计划目录无效。")
    return base


def manifest(case, key, case_sha):
    directory = records.folder(_root(case), key, HASH)
    path = records.regular(directory/"index.json")
    check(path.stat().st_size <= 16*1024**2, "医院计划索引过大。")
    content = path.read_bytes()
    check(_digest(content) == key, "医院计划索引校验失败。")
    data = json.loads(content)
    check(data["schema"] == 1 and data["case_sha"] == case_sha, "医院计划与本机影像不一致。")
    return directory, data


def bundles(case, case_sha):
    if not os.path.lexists(case/"hospital"):
        return []
    return [(p.name, manifest(case, p.name, case_sha)[1]) for p in sorted(_root(case).iterdir())
            if re.fullmatch(HASH, p.name)]


def compatible(case, bundle):
    if not bundle:
        return True
    return all(info["chain"] == bundle[1]["chain"]
               for _, info in bundles(case, st.sha(case/"case.json")))


def publish(case, bundle):
    if not bundle:
        return
    directory, info = bundle
    case_sha = st.sha(records.regular(case/"case.json"))
    content = st.canonical(dict(info, case_sha=case_sha))
    check(len(content) <= 16*1024**2, "医院计划索引过大。")
    key = _digest(content)
    target = _root(case, create=True)/key
    if os.path.lexists(target):
        old, _ = manifest(case, key, case_sha)
        for row in info["plans"]:
            if "sha" in row:
                checked_file(old, row["sha"], ".json")
            for dose in row["doses"]:
                checked_file(old, dose["sha"], ".bin", length=dose["bytes"])
        return
    st.write(directory/"index.json", content)
    directory.rename(target)


def distinct(found):
    """Hide superseded subsets when the same plan is reimported with more dose files."""
    candidates = [(key, i, row) for key, info in found for i, row in enumerate(info["plans"])]
    candidates.sort(key=lambda r: ("sha" not in r[2], -len(r[2]["doses"]), r[2].get("skipped", 0),
                                   -r[2].get("geometry_version", 1), -r[2].get("reference_version", 0)))
    seen = {}
    for key, i, row in candidates:
        sources = {d["source"] for d in row["doses"]}
        previous = seen.setdefault(row["source"], [])
        if any(sources <= old for old in previous):
            continue
        previous.append(sources)
        yield key, i, row


def summary(case, case_sha):
    try:
        found = bundles(case, case_sha)
        if not found:
            return None
        rows = [row for _, _, row in distinct(found)]
        return dict(plans=sum("sha" in row for row in rows),
                    doses=sum(len(row["doses"]) for row in rows),
                    skipped=sum(row.get("skipped", 0)+int("issue" in row) for row in rows),
                    revision=_digest(st.canonical([key for key, _ in found])))
    except (OSError, *_INVALID):
        return dict(error=True, plans=0, doses=0, skipped=1)


def checked_file(directory, sha, suffix, *, length=None):
    check(type(sha) is str and re.fullmatch(HASH, sha), "医院数据标识无效。")
    file = records.regular(directory/(sha[:20]+suffix))
    size = file.stat().st_size
    check((size <= 64*1024**2 if length is None else size == length <= rt_dose.MAX_BYTES)
          and st.sha(file) == sha, "医院计划或剂量校验失败，请核对本机副本。")
    return file
