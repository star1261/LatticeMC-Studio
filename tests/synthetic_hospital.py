"""Small, fabricated RT objects. No external files or treatment data required."""
from pathlib import Path

import numpy as np
from pydicom import uid
from pydicom.tag import Tag

import synthetic_ct as ct
import synthetic_rois

item = ct.sequence_item


def reference(sop, key):
    return item(ReferencedSOPClassUID=sop, ReferencedSOPInstanceUID=ct.uid(key))


def beam(n=1, *, mlc="MLCX", rotating=True):
    x = item(RTBeamLimitingDeviceType="ASYMX", NumberOfLeafJawPairs=1)
    y = item(RTBeamLimitingDeviceType="ASYMY", NumberOfLeafJawPairs=1)
    leaves = item(RTBeamLimitingDeviceType=mlc, NumberOfLeafJawPairs=4,
                  LeafPositionBoundaries=[-40, -20, 0, 20, 40], SourceToBeamLimitingDeviceDistance=340.)
    frames = []
    for idx, weight in enumerate([0, 20, 20, 100]):
        axes = []
        if not idx:
            for name, pos in (("ASYMX", [-38, 39]), ("ASYMY", [-31, 32])):
                axes.append(item(RTBeamLimitingDeviceType=name, LeafJawPositions=pos))
        axes.append(item(RTBeamLimitingDeviceType=mlc,
                         LeafJawPositions=[-15+idx, -28, -30, -8, 10, 21, 15, 12+2*idx]))
        point = item(ControlPointIndex=idx, CumulativeMetersetWeight=weight,
                     GantryAngle=[350, 359, 1, 15][idx] if rotating else 90,
                     GantryRotationDirection="CW" if rotating and idx < 3 else "NONE",
                     BeamLimitingDevicePositionSequence=axes)
        if not idx:
            point.IsocenterPosition = ct.CENTER.tolist()
            point.NominalBeamEnergy = 6.
            point.PatientSupportAngle = 0.
            point.PatientSupportRotationDirection = "NONE"
            point.BeamLimitingDeviceAngle = 12.
            point.BeamLimitingDeviceRotationDirection = "NONE"
        frames.append(point)
    return item(BeamNumber=n, TreatmentDeliveryType="TREATMENT", RadiationType="PHOTON",
                TreatmentMachineName="NOT-A-REAL-LINAC", SourceAxisDistance=1000.,
                BeamType="DYNAMIC", PrimaryDosimeterUnit="MU", BeamLimitingDeviceSequence=[x, y, leaves],
                NumberOfControlPoints=len(frames), ControlPointSequence=frames,
                FinalCumulativeMetersetWeight=100.)


def plan(path, name="test-rp", rs="rt-object"):
    ds = ct.new_file(path, uid.RTPlanStorage, name, name+"-series", "RTPLAN", 4)
    ds.FrameOfReferenceUID = ct.uid("frame")
    ds.RTPlanLabel = "PRIVATE-PATIENT"
    ds.RTPlanGeometry = "PATIENT"
    ds.ReferencedStructureSetSequence = [reference(uid.RTStructureSetStorage, rs)]
    ds.PatientSetupSequence = [item(PatientSetupNumber=1, PatientPosition="HFS")]
    ds.BeamSequence = [beam(), beam(3, mlc="MLCY", rotating=False)]
    ds.FractionGroupSequence = [item(FractionGroupNumber=1, NumberOfFractionsPlanned=4,
                                    NumberOfBeams=2, ReferencedBeamSequence=[
                                        item(ReferencedBeamNumber=3, BeamMeterset=123.),
                                        item(ReferencedBeamNumber=1, BeamMeterset=275.)])]
    return ds


def dose(path, name="test-rd", rp="test-rp", *, relative=False):
    ds = ct.new_file(path, uid.RTDoseStorage, name, name+"-series", "RTDOSE", 5)
    ds.FrameOfReferenceUID = ct.uid("frame")
    ds.ReferencedRTPlanSequence = [reference(uid.RTPlanStorage, rp)]
    ds.ReferencedStructureSetSequence = [reference(uid.RTStructureSetStorage, "rt-object")]
    ds.DoseGridScaling = .01
    ds.DoseType = "PHYSICAL"
    ds.DoseSummationType = "PLAN"
    ds.DoseUnits = "RELATIVE" if relative else "GY"
    ds.BitsAllocated = ds.BitsStored = 16
    ds.HighBit = 15
    ds.PixelRepresentation = 0
    ds.SamplesPerPixel = 1
    ds.PhotometricInterpretation = "MONOCHROME2"
    ds.ImagePositionPatient = (ct.CENTER-[72, 84, 80]).tolist()
    ds.ImageOrientationPatient = [1., 0., 0., 0., 1., 0.]
    ds.PixelSpacing = [12., 9.]
    ds.NumberOfFrames, ds.Rows, ds.Columns = 9, 15, 17
    ds.FrameIncrementPointer = Tag(0x3004000c)
    ds.GridFrameOffsetVector = [0, 17, 40, 62, 80, 90, 112, 139, 160]
    z, y, x = np.ogrid[:9, :15, :17]
    ds.PixelData = (z*500+y*20+x*4).astype("<u2").tobytes()
    return ds


def create(path: Path):
    synthetic_rois.create(path)
    root = path/"reference"
    plan(root/"RP").save_as(root/"RP", enforce_file_format=True)
    dose(root/"RD").save_as(root/"RD", enforce_file_format=True)
    return root
