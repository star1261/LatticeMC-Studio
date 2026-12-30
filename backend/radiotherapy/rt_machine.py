"""Geometric photon head, restricted to the independent water research bench.

This side of the interface owns the angular transform, virtual spectra and
transport entry surface. The delivery sampler in rt_delivery owns the time
and aperture distribution. No conversion from machine units to Gy is defined.
"""
from __future__ import annotations

from dataclasses import dataclass
import math

import numpy as np

import rt_plan
import settings as st
from settings import check


MODEL = "point-head-water-v1"
ENTRY_MM = 270.0
ANGLES = ("gantry", "collimator", "couch")
MAX_RADIUS_MM = 255.0


@dataclass(frozen=True)
class PhotonHead:
    """Uniform projected fluence upstream of ideal opaque jaws and one MLC."""
    spectrum: str

    def __post_init__(self):
        check(self.spectrum in ("6mv", "6fff"), "请指定研究用的 6 MV 或 6 MV FFF 能谱。")

    def description(self):
        return dict(model=MODEL, source="divergent-point", aperture="opaque-jaws-and-leaves",
                    spectrum=self.spectrum, spectrum_sha256=st.SPECTRA[self.spectrum],
                    nominal_mv=6, calibrated=False, absolute_dose=False, patient=False,
                    spatial_fluence="uniform-at-isocentre", entry_sphere_mm=ENTRY_MM,
                    interpolation="linear-in-meterset", coordinates="LPS-centred-mm")

    def check_beam(self, beam, reference):
        frames = beam["frames"]
        no = beam["no"]
        name = f"射束 {no} "
        check(beam["mu_unit"], name+"的计量单位未确认为 MU。")
        check(rt_plan.projection(beam, frames[0]) is not None,
              name+(" ".join(beam["warnings"]) or "的体位、入射方向或床角无法可靠转换。")
              +" 水箱模拟已停用。")
        check(500 <= beam["sad_mm"] <= 2500, name+"的源轴距超出研究模型范围。")
        hints = beam.get("source_hints", {})
        check(not hints.get("table_translation"), name+"含治疗床平移，暂不能模拟。")
        check(not beam["warnings"] and not hints.get("extra_devices"),
              name+"含附加装置或回放警告，请先核对计划。")
        mode = hints.get("fluence", "unknown")
        check(mode in ("unknown", "fff" if self.spectrum == "6fff" else "standard"),
              name+"的束流模式与研究能谱不匹配，或该模式尚不支持。")
        check(sum(k.startswith("MLC") for k in beam["devices"]) <= 1,
              name+"含多层 MLC，当前只支持一层 MLCX 或 MLCY。")
        check(beam["position"] == reference["position"]
              and all(math.dist(f["iso"], reference["frames"][0]["iso"]) <= 0.01 for f in frames),
              "当前水箱要求同一体位和等中心，请选择单束或同中心的分次组。")
        for i, (a, b) in enumerate(zip(frames, frames[1:])):
            if a["step"] <= 0:
                continue
            check(a["energy"] == b["energy"] == 6,
                  name+"的出束能量并非 6 MV，不能套用现有研究能谱。")
            check(beam["dynamic"] or (a["positions"] == b["positions"] and
                                     not any(a[k+"_delta"] for k in ANGLES)),
                  name+f"标为静态，但在控制点 {i} 至 {i+1} 期间边运动边出束。")
        return mode

    @staticmethod
    def rays(geometry, t, u, v):
        """Map open isocentre points to (x,y,z,dx,dy,dz) inside the air world.

        One row of geometry per photon. This is the vector form of
        rt_plan.projection with the common isocentre translated to (0,0,0).
        The entry sphere encloses every corner of the 300 mm water cube
        but fits inside the 600 mm air world. Do not reject rays missing water.
        """
        angles = np.deg2rad(geometry[:, :3]+t[:, None]*geometry[:, 3:6])
        sg, sb, sc = np.sin(angles).T
        cg, cb, cc = np.cos(angles).T
        sad = geometry[:, 6]
        transverse = cb*u-sb*v
        along = sb*u+cb*v

        def lps(x, y, z):
            table = np.stack((cc*x+sc*y, -sc*x+cc*y, z), axis=1)
            axes = np.abs(geometry[:, 7:10]).astype(np.intp)-1
            return np.take_along_axis(table, axes, axis=1)*np.sign(geometry[:, 7:10])

        iso = lps(cg*transverse, along, -sg*transverse)
        source = lps(sad*sg, np.zeros_like(sg), sad*cg)
        direction = iso-source
        direction /= np.linalg.norm(direction, axis=1)[:, None]
        near = iso-direction*np.sum(iso*direction, axis=1)[:, None]
        chord = ENTRY_MM**2-np.sum(near*near, axis=1)
        check(np.all(chord > 0), "存在超出水箱入射面的开野，已停止。")
        origin = near-direction*np.sqrt(chord)[:, None]
        return np.ascontiguousarray(np.column_stack((origin, direction)), dtype="<f8")


def geometry(beam, frame):
    return ([frame[k] for k in ANGLES]+[frame[k+"_delta"] for k in ANGLES]+
            [beam["sad_mm"], *rt_plan._POSE[beam["position"]]])


def example_plan():
    """Build a synthetic DICOM dataset and feed it through the production reader."""
    from pydicom.dataset import Dataset
    from pydicom.uid import RTPlanStorage

    def item(**values):
        d = Dataset()
        for key, value in values.items():
            setattr(d, key, value)
        return d

    def make(no, angles, weights, direction, mlc=None):
        devices = [item(RTBeamLimitingDeviceType=axis, NumberOfLeafJawPairs=1)
                   for axis in ("ASYMX", "ASYMY")]
        if mlc:
            devices.append(item(RTBeamLimitingDeviceType=mlc, NumberOfLeafJawPairs=20,
                                LeafPositionBoundaries=list(range(-50, 51, 5))))
        cps = []
        for i, (g, w) in enumerate(zip(angles, weights)):
            shift = 18*math.sin(i*1.4) if mlc else 0
            field = {"ASYMX": [-45+shift/3, 45+shift/3], "ASYMY": [-40, 40]}
            if mlc:
                widths = [max(0, 27-0.40*(k-9.5)**2+5*math.cos(k*.7+i)) for k in range(20)]
                centres = [shift+6*math.sin(k*.55+i) for k in range(20)]
                field[mlc] = [round(c+side*r, 5) for side in (-1, 1)
                              for c, r in zip(centres, widths)]
            pos = [item(RTBeamLimitingDeviceType=k, LeafJawPositions=a) for k, a in field.items()]
            cps.append(item(ControlPointIndex=i, CumulativeMetersetWeight=w,
                            GantryAngle=g, GantryRotationDirection=direction if i+1 < len(angles) else "NONE",
                            BeamLimitingDeviceAngle=20 if mlc else 0,
                            BeamLimitingDeviceRotationDirection="NONE", PatientSupportAngle=0,
                            PatientSupportRotationDirection="NONE", IsocenterPosition=[0, 0, 0],
                            NominalBeamEnergy=6, BeamLimitingDevicePositionSequence=pos))
        return item(BeamNumber=no, BeamType="DYNAMIC" if mlc else "STATIC",
                    RadiationType="PHOTON", PrimaryDosimeterUnit="MU", SourceAxisDistance=1000,
                    PrimaryFluenceModeSequence=[item(FluenceMode="STANDARD")],
                    BeamLimitingDeviceSequence=devices, ControlPointSequence=cps,
                    NumberOfControlPoints=len(cps), FinalCumulativeMetersetWeight=100)

    beams = [make(1, [250, 290, 330, 350, 10, 50, 90, 110],
                  [0, 12, 33, 47, 47, 68, 91, 100], "CW", "MLCX"),
             make(2, [90]*5, [0, 20, 40, 75, 100], "NONE", "MLCY"),
             make(3, [0, 0], [0, 100], "NONE")]
    refs = [item(ReferencedBeamNumber=i, BeamMeterset=mu) for i, mu in ((1, 260), (2, 90), (3, 50))]
    group = item(FractionGroupNumber=1, NumberOfFractionsPlanned=1, NumberOfBeams=3,
                 ReferencedBeamSequence=refs)
    ds = item(SOPClassUID=RTPlanStorage, Modality="RTPLAN", RTPlanGeometry="PATIENT",
              PatientSetupSequence=[item(PatientSetupNumber=1, PatientPosition="HFS")],
              BeamSequence=beams, FractionGroupSequence=[group])
    return rt_plan.parse(ds, ct_position="HFS")
