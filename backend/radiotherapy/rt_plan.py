"""Read conventional RT Plan beam geometry for local research review.

All aperture positions are projected to isocentre in the IEC beam limiting
device frame. Only allowlisted fields leave the DICOM reader. No treatment
machine names, free text, patient data or raw UIDs are part of the result.
"""
from __future__ import annotations

import math

from pydicom import uid
from settings import check


def number(value, *, positive=False):
    x = float(value)
    check(math.isfinite(x) and abs(x) <= 1e8 and (not positive or x > 0),
          "计划或剂量数值无效。")
    return x


def vector(values, n):
    check(not isinstance(values, (str, bytes)) and len(values) == n, "坐标或叶片数组长度有误。")
    return [number(x) for x in values]


def integer(x, lo=0, hi=2_147_483_647):
    i = int(x)
    check(float(x) == i and lo <= i <= hi, "计划中的编号或数量不合法。")
    return i


def rotation(start, end, direction, *, reverse=False):
    """Signed IEC increment for the following segment, including a full turn."""
    same = math.isclose((end-start) % 360, 0., abs_tol=1e-8)
    if direction == "NONE":
        check(same, "机架、准直器或治疗床角度与旋转方向矛盾。")
        return 0.
    check(direction in ("CW", "CC"), "旋转方向无效。")
    sign = 1 if (direction == "CW") != reverse else -1
    return sign * (360. if same else ((end-start)*sign) % 360.)


# For each LPS component give the signed, one-based table axis at zero
# angles. Apply the inverse patient support rotation before this mapping.
_POSE = {"HFS": (1, -3, 2), "HFP": (-1, 3, 2), "FFS": (-1, -3, -2), "FFP": (1, 3, -2),
         "HFDR": (3, 1, 2), "HFDL": (-3, -1, 2), "FFDR": (3, -1, -2), "FFDL": (-3, 1, -2)}


def projection(beam, frame):
    """IEC gantry, beam limiting device and patient support axes to LPS.

    Basis u,v is the isocentre plane in the collimator frame. The positive
    normal points from isocentre to source. Do not infer unknown patient poses.
    """
    pose = beam["position"]
    if pose not in _POSE or beam["tilt"] or beam.get("projection_blocked"):
        return None
    # Legacy plans only recorded agreement for HFS. Never infer another
    # orientation from a single tag or override a failed surface-entry check.
    if beam.get("ct_position", "HFS") != pose:
        return None
    g, b, c = [math.radians(frame[k]) for k in ("gantry", "collimator", "couch")]
    sg, cg = math.sin(g), math.cos(g)
    sb, cb = math.sin(b), math.cos(b)
    sc, cc = math.sin(c), math.cos(c)

    def lps(x, y, z):
        table = (cc*x+sc*y, -sc*x+cc*y, z)
        return [table[i-1] if i > 0 else -table[-i-1] for i in _POSE[pose]]

    u = lps(cg*cb, sb, -sg*cb)
    v = lps(-cg*sb, cb, sg*sb)
    w = lps(sg, 0, cg)
    source = [p+beam["sad_mm"]*d for p, d in zip(frame["iso"], w)]
    return dict(u=u, v=v, normal=w, source=source)


def _check_entry(beam, seq):
    # An internal consistency check for display, never a commissioning limit.
    errors = []
    for index, (frame, cp) in enumerate(zip(beam["frames"], seq)):
        if cp.get("SurfaceEntryPoint") is None or cp.get("SourceToSurfaceDistance") is None:
            continue
        basis = projection(beam, frame)
        if not basis:
            return
        pos = vector(cp.SurfaceEntryPoint, 3)
        ssd = number(cp.SourceToSurfaceDistance, positive=True)
        expected = [x-ssd*w for x, w in zip(basis["source"], basis["normal"])]
        diff = [x-y for x,y in zip(pos, expected)]
        along = sum(x*y for x,y in zip(diff, basis["normal"]))
        transverse = math.hypot(*(x-along*y for x,y in zip(diff, basis["normal"])))
        errors.append(math.dist(pos, expected))
        frame["entry_check"] = dict(index=index, error_mm=errors[-1],
                                    transverse_mm=transverse, axial_mm=along)
    if errors:
        beam["entry_error_mm"] = max(errors)
        if max(errors) > .5:
            beam["projection_blocked"] = True
            worst = max((f["entry_check"] for f in beam["frames"] if "entry_check" in f),
                        key=lambda item: item["error_mm"])
            beam["warnings"].append(f"控制点 {worst['index']+1} 的入射点偏差 {max(errors):.2f} mm，已关闭患者投影。")


def _devices(beam, sad):
    devices = {}
    axes = set()
    for d in beam.BeamLimitingDeviceSequence:
        name = str(d.RTBeamLimitingDeviceType)
        check(name in ("X", "Y", "ASYMX", "ASYMY", "MLCX", "MLCY"),
              "暂不支持这种限束装置。")
        axis = name[-1]
        multi = name.startswith("MLC")
        check((axis, multi) not in axes, "存在重复的限束装置。")
        axes.add((axis, multi))
        pairs = integer(d.NumberOfLeafJawPairs, 1, 512 if multi else 1)
        info = dict(pairs=pairs)
        if multi:
            bounds = vector(d.LeafPositionBoundaries, pairs+1)
            check(all(a < b for a, b in zip(bounds, bounds[1:])), "叶片边界顺序无效。")
            info["bounds"] = bounds
        if d.get("SourceToBeamLimitingDeviceDistance") is not None:
            info["distance_mm"] = number(d.SourceToBeamLimitingDeviceDistance, positive=True)
            check(info["distance_mm"] < sad, "限束装置距离超出范围。")
        devices[name] = info
    check(devices and all(any(n.endswith(axis) or n.startswith("MLC") for n in devices)
                          for axis in "XY"), "照射野边界不完整。")
    return devices


_ANGLES = (("gantry", "Gantry"), ("collimator", "BeamLimitingDevice"), ("couch", "PatientSupport"))
_ACCESSORIES = ("NumberOfWedges", "NumberOfCompensators", "NumberOfBlocks", "NumberOfBoli",
                "NumberOfRangeShifters", "NumberOfLateralSpreadingDevices")


def _source_hints(b, seq):
    """Keep only categorical delivery flags. No vendor tags or identifiers."""
    mode = "unknown"
    modes = b.get("PrimaryFluenceModeSequence", [])
    if modes:
        first = modes[0]
        mode = "unsupported"
        if len(modes) == 1:
            if first.get("FluenceMode") == "STANDARD":
                mode = "standard"
            elif first.get("FluenceMode") == "NON_STANDARD" and str(
                    first.get("FluenceModeID", "")).strip().upper() == "FFF":
                mode = "fff"
    travel = False
    for key in ("TableTopVerticalPosition", "TableTopLongitudinalPosition",
                "TableTopLateralPosition"):
        values = [c.get(key) for c in seq if c.get(key) is not None]
        if values and (seq[0].get(key) is None or any(v != values[0] for v in values)):
            travel = True
    return dict(fluence=mode, table_translation=travel,
                extra_devices=bool(any(b.get(k) for k in (
                    "WedgeSequence", "CompensatorSequence", "BlockSequence",
                    "ReferencedBolusSequence", "ApplicatorSequence", "GeneralAccessorySequence"))))


def _beam(b, setups, ct_position):
    check(b.get("RadiationType") == "PHOTON", "仅支持光子束回放。")
    check(b.get("BeamType") in ("STATIC", "DYNAMIC"), "无法确定射束类型。")
    check(b.get("EnhancedRTBeamLimitingDeviceDefinitionFlag", "NO") != "YES",
          "暂不支持增强型限束装置。")
    sad = number(b.SourceAxisDistance, positive=True)
    devices = _devices(b, sad)
    seq = b.ControlPointSequence
    check(integer(b.NumberOfControlPoints, 2, 10000) == len(seq), "控制点数量不一致。")
    final = number(b.FinalCumulativeMetersetWeight, positive=True)
    position = None
    if "ReferencedPatientSetupNumber" in b:
        position = setups.get(integer(b.ReferencedPatientSetupNumber))
    elif len(set(setups.values())) == 1:
        position = next(iter(setups.values()))
    warnings = []
    if any(integer(b.get(k, 0)) for k in _ACCESSORIES) or b.get("ApplicatorSequence"):
        warnings.append("含附加装置，开野图只显示叶片和准直器。")
    if not position or (position != "HFS" and not ct_position):
        warnings.append("体位信息不足，已关闭患者投影。")
    if b.get("PrimaryDosimeterUnit") != "MU":
        warnings.append("未确认 MU 单位，仅显示相对权重。")
    frames = []
    travel = 0.
    tilted = False
    previous = {}
    for i, c in enumerate(seq):
        check(integer(c.ControlPointIndex) == i, "控制点索引不连续。")
        state = dict(previous)
        pos = dict(previous.get("positions", {}))
        updated = set()
        for item in c.get("BeamLimitingDevicePositionSequence", []):
            name = str(item.RTBeamLimitingDeviceType)
            check(name in devices and name not in updated, "控制点中有重复或未知限束装置。")
            updated.add(name)
            arr = vector(item.LeafJawPositions, devices[name]["pairs"]*2)
            check(all(abs(v) < 5000 for v in arr), "限束位置超出范围。")
            if not name.startswith("MLC"):
                check(arr[0] <= arr[1], "准直器开口次序有误。")
            pos[name] = arr
        check(pos.keys() == devices.keys(), "缺少起始叶片或准直器位置。")
        state["positions"] = pos
        for k, attr in _ANGLES:
            if attr+"Angle" in c:
                a = number(c.get(attr+"Angle"))
                check(-360 <= a <= 360, "旋转角度超出范围。")
                state[k] = a % 360
            if attr+"RotationDirection" in c:
                direction = str(c.get(attr+"RotationDirection"))
                check(direction in ("CW", "CC", "NONE"), "不支持该旋转方向。")
                state[k+"_dir"] = direction
            check(k in state, "控制点缺少机架、准直器或治疗床角度。")
            state.setdefault(k+"_dir", "NONE")
        if "IsocenterPosition" in c:
            state["iso"] = vector(c.IsocenterPosition, 3)
        if "NominalBeamEnergy" in c:
            state["energy"] = number(c.NominalBeamEnergy, positive=True)
        if c.get("DoseRateSet") is not None:
            state["rate"] = number(c.DoseRateSet)
            check(state["rate"] >= 0, "剂量率无效。")
        if any(c.get(key) is not None and number(c.get(key)) % 360 != 0 for key in
               ("TableTopPitchAngle", "TableTopRollAngle", "TableTopEccentricAngle",
                "GantryPitchAngle")):
            tilted = True
        check("iso" in state and "energy" in state, "控制点缺少等中心或标称能量。")
        weight = number(c.CumulativeMetersetWeight)
        check(0 <= weight <= final and (weight == 0 if not i else weight >= previous["weight"]),
              "控制点累积权重起点、范围或次序有误。")
        state["weight"] = weight
        state["fraction"] = weight/final
        if i:
            if weight > previous["weight"]:
                check(state["energy"] == previous["energy"], "出束段内能量改变。")
            for k, _ in _ANGLES:
                delta = rotation(previous[k], state[k], previous[k+"_dir"], reverse=k != "gantry")
                previous[k+"_delta"] = delta
                if k == "gantry":
                    travel += abs(delta)
            previous["step"] = (weight-previous["weight"])/final
        frames.append(state)
        previous = state
    check(frames[-1]["weight"] == final, "终点权重与声明不一致。")
    frames[-1].update(step=0., gantry_delta=0., collimator_delta=0., couch_delta=0.)
    if tilted:
        warnings.append("含额外的床或机架倾角，省略患者方向投影。")
    dynamic = b.BeamType == "DYNAMIC"
    mlc = any(k.startswith("MLC") for k in devices)
    kind = ("动态弧" if dynamic and mlc else "弧形") if travel else (
            "固定角度调强" if mlc and (dynamic or len(seq) > 2) else "固定野")
    beam = dict(no=integer(b.BeamNumber), kind=kind, sad_mm=sad, position=position,
                devices=devices, frames=frames, travel_deg=travel, dynamic=dynamic,
                final_weight=final, mu_unit=b.get("PrimaryDosimeterUnit") == "MU",
                tilt=tilted, warnings=warnings, source_hints=_source_hints(b, seq))
    if ct_position and position:
        if ct_position != position:
            beam["projection_blocked"] = True
            warnings.append("影像与计划的体位标记不一致，已关闭患者投影。")
        else:
            beam["ct_position"] = position
    _check_entry(beam, seq)
    return beam


def _groups(ds, beams):
    result = []
    used = set()
    for g in ds.get("FractionGroupSequence", []):
        key = integer(g.FractionGroupNumber)
        check(key not in used, "分次组编号重复。")
        used.add(key)
        count = g.get("NumberOfFractionsPlanned")
        metersets = {}
        for ref in g.get("ReferencedBeamSequence", []):
            beam = integer(ref.ReferencedBeamNumber)
            check(beam in beams and str(beam) not in metersets, "分次组有未匹配或重复射束。")
            mu = ref.get("BeamMeterset")
            value = number(mu) if mu is not None else None
            check(value is None or value >= 0, "分次组机器跳数无效。")
            metersets[str(beam)] = value
        check(len(metersets) == integer(g.NumberOfBeams), "分次组射束计数不符。")
        result.append(dict(no=key, fractions=integer(count) if count is not None else None,
                           metersets=metersets))
    return result


def parse(ds, *, ct_position=None):
    check(ds.SOPClassUID == uid.RTPlanStorage and ds.Modality == "RTPLAN"
          and ds.get("RTPlanGeometry") == "PATIENT", "仅支持患者坐标系下的常规外照射计划。")
    setups = {}
    for s in ds.get("PatientSetupSequence", []):
        key = integer(s.PatientSetupNumber)
        check(key not in setups, "体位编号重复。")
        p = s.get("PatientPosition")
        setups[key] = str(p) if p in _POSE else None
    seq = ds.get("BeamSequence", [])
    check(0 < len(seq) <= 512, "缺少可读的外照射射束。")
    numbers = {integer(b.BeamNumber) for b in seq}
    check(len(numbers) == len(seq), "计划射束编号重复。")
    groups = _groups(ds, numbers)
    beams, skipped = [], 0
    check(sum(len(b.get("ControlPointSequence", [])) for b in seq) <= 40000, "控制点总数过多。")
    for b in seq:
        if b.get("TreatmentDeliveryType", "TREATMENT") != "TREATMENT":
            skipped += 1
            continue
        beam = _beam(b, setups, ct_position)
        beams.append(beam)
    check(beams, "没有可回放的治疗射束。")
    return dict(beams=beams, groups=groups, excluded=skipped)
