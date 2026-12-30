"""C.8.8.3. Read-only RT Dose references, independent of display and MU scaling."""
from __future__ import annotations

from pydicom.tag import Tag
from pydicom.uid import RTPlanStorage

from rt_plan import integer
from settings import check

MEDIUM = Tag(0x3004, 0x0084)  # May be absent from the installed dictionary.
MEDIA = {"DOSE_TO_WATER", "DOSE_TO_MEDIUM"}
CORRECTIONS = {"WATER", "IMAGE", "ROI_OVERRIDE"}
SINGLE = {"FRACTION_SESSION", "BEAM_SESSION"}
EXTERNAL = {"PLAN", "FRACTION", "BEAM", "CONTROL_POINT", *SINGLE}
_INVALID = (ValueError, OverflowError, AttributeError, IndexError, TypeError, KeyError, UnicodeError)


def _medium(ds):
    elem = ds.get(MEDIUM)
    if elem is None:
        return "UNKNOWN"
    value = elem.value
    if isinstance(value, bytes):  # Implicit VR decoded as UN by older pydicom.
        if elem.VR != "UN" or len(value) > 16:
            return "INVALID"
        value = value.decode("ascii", errors="replace").strip(" ")
    return value if isinstance(value, str) and value in MEDIA else "INVALID"


def _corrections(ds):
    raw = ds.get("TissueHeterogeneityCorrection")
    if raw is None:
        return []
    seq = [raw] if isinstance(raw, str) else raw
    try:
        if 1 <= len(seq) <= 3 and all(isinstance(s, str) and s in CORRECTIONS for s in seq):
            return sorted(set(seq))
    except TypeError:
        pass
    return ["INVALID"]


def index(ds, plan):
    """Keep only the small in-memory index needed while staging this plan."""
    non_external = set()
    try:
        for g in ds.get("FractionGroupSequence", []):
            if g.get("ReferencedBrachyApplicationSetupSequence") or integer(
                    g.get("NumberOfBrachyApplicationSetups", 0)):
                non_external.add(integer(g.FractionGroupNumber))
    except _INVALID:
        return None
    return dict(groups={g["no"]: g for g in plan["groups"]}, other=non_external,
                frames={b["no"]: len(b["frames"]) for b in plan["beams"]},
                instance=ds.SOPInstanceUID)


def _one(seq):
    check(len(seq) == 1, "引用数量错误。")
    return seq[0]


def _references(ds, plan, kind):
    check(plan and kind in EXTERNAL, "未支持的计划或剂量范围。")
    rp = _one(ds.ReferencedRTPlanSequence)
    check(rp.ReferencedSOPInstanceUID == plan["instance"] and
          rp.ReferencedSOPClassUID == RTPlanStorage, "剂量引用了另一计划。")
    refs = rp.get("ReferencedFractionGroupSequence", [])
    groups = plan["groups"]
    check(0 < len(groups) <= 512, "分次组缺失或过多。")
    if kind == "PLAN" and not refs:
        selected = sorted(groups)
        explicit = {}
    else:
        ref = _one(refs)
        no = integer(ref.ReferencedFractionGroupNumber)
        check(no in groups and (kind != "PLAN" or len(groups) == 1), "无法确认分次组。")
        check(not ref.get("ReferencedBrachyApplicationSetupSequence"), "非外照射。")
        selected, explicit = [no], {no: ref.get("ReferencedBeamSequence", [])}
    result = []
    for no in selected:
        g = groups[no]
        check(no not in plan["other"], "混合照射计划。")
        seq = explicit.get(no, [])
        full = kind in ("PLAN", "FRACTION", "FRACTION_SESSION")
        check(len(seq) <= 512 and (full or len(seq)), "射束引用缺失。")
        present = {int(b) for b in g["metersets"]}
        check(present, "缺少射束。")
        wanted = set()
        segments = []
        for b in seq:
            i = integer(b.ReferencedBeamNumber)
            check(i in present and i not in wanted, "重复或跨分次组的射束。")
            wanted.add(i)
            points = b.get("ReferencedControlPointSequence", [])
            if kind == "CONTROL_POINT":
                pair = _one(points)
                start = integer(pair.ReferencedStartControlPointIndex)
                stop = integer(pair.ReferencedStopControlPointIndex)
                check(start+1 == stop < plan["frames"][i], "无效的控制点范围。")
                segments.append([i, start, stop])
            else:
                check(not points, "剂量范围与控制点不一致。")
        if full:
            check(not wanted or wanted == present, "全组与射束引用不一致。")
            wanted = present
        check(wanted <= plan["frames"].keys(), "存在未读取的射束。")
        result.append(dict(no=no, fractions=g["fractions"], beams=sorted(wanted),
                           segments=sorted(segments)))
    check(sum(len(r["beams"]) for r in result) <= 4096, "剂量关联超出预览容量。")
    return result


def describe(ds, plan):
    """A bad optional reference can block matching, never discard readable dose pixels."""
    scope = str(ds.get("DoseSummationType", ""))
    out = dict(version=1, medium=_medium(ds), corrections=_corrections(ds),
               period="session" if scope in SINGLE else
               "interval" if scope == "CONTROL_POINT" else "course" if scope in EXTERNAL else "unknown",
               verified=False, groups=[])
    if not plan or scope not in EXTERNAL:
        return out
    try:
        out["groups"] = _references(ds, plan, scope)
    except _INVALID:
        return out
    out["verified"] = True
    return out


def match(info, *, expected, medium, same_plan):
    """Check delivery scope after independent case, frame and plan identity checks.

    A matched scope does not establish machine commissioning or absolute units.
    """
    detail = info.get("reference", {})
    if not same_plan:
        return "plan"
    if (detail.get("version") != 1 or detail.get("verified") is not True
            or not detail.get("groups") or info.get("scope") not in EXTERNAL):
        return "unverified"
    if any(key not in expected or expected[key] != detail[key] for key in ("period", "groups")):
        return "delivery"
    if detail["period"] == "course" and any(not g["fractions"] for g in detail["groups"]):
        return "fractions"
    if detail.get("medium") not in MEDIA or detail["medium"] != medium:
        return "medium"
    if "INVALID" in detail.get("corrections", []):
        return "correction"
    return "matched"


def water_preview(plan, delivery, doses):
    """Only match projected delivery metadata. A water phantom is never the patient."""
    group = _one([g for g in plan["groups"] if g["no"] == delivery["group"]])
    selected = sorted(b["no"] for b in delivery["beams"])
    spec = dict(period="session", groups=[dict(no=group["no"], fractions=group["fractions"],
                                             beams=selected, segments=[])])
    reasons = []
    for index, info in enumerate(doses):
        # All dose entries belong to this very plan in the same sealed bundle.
        state = match(info, expected=spec, medium="DOSE_TO_WATER", same_plan=True)
        if state == "matched" and info.get("unit") != "GY":
            state = "unit"
        reasons.append(dict(index=index, scope=info["scope"], state=state))
    return dict(expected=spec, doses=reasons, same_geometry=False, absolute_comparison=False)
