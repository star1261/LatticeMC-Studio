"""Deterministic, entirely synthetic inputs for Studio's local CT importer.

This fixture is a coordinate test with coarse rectangular structures, not an
anatomical model. It reads no external scans. The only input to the CLI is a
new destination and an optional request to prepare the generated example.
"""
from __future__ import annotations

import argparse
import csv
from pathlib import Path
import sys
import uuid

import numpy as np
from pydicom.dataset import Dataset, FileDataset, FileMetaDataset
from pydicom.uid import CTImageStorage, ExplicitVRLittleEndian, RTStructureSetStorage

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import anatomy
import settings


# Deliberately asymmetric XYZ sizes, pixel spacing and origin. A permutation
# of axes, reversal or use of the wrong slice indices changes the observations.
CENTER = np.array((37.5, -52.25, 68.75))
SPACING = (6, 8, 10)
REF_SHAPE = (61, 45, 39)
INSET = (4, 3, 4)
VNC_SHAPE = (53, 39, 31)
RELATIVE = np.array([
    [0, 0, 0], [30, 0, 0], [-30, 0, 0], [0, 32, 0],
    [0, -32, 0], [0, 0, 30], [0, 0, -30],
], dtype=float)
REF_CASE = "ctdemo"
VNC_CASE = "ctvncdemo"


def uid(label):
    value = uuid.uuid5(uuid.NAMESPACE_DNS, "studio-fixture-v1." + label + ".invalid")
    return "2.25." + str(value.int)


def sequence_item(**fields):
    item = Dataset()
    for name, value in fields.items():
        setattr(item, name, value)
    return item


def new_file(path, kind, key, sequence, modality, number):
    meta = FileMetaDataset()
    meta.MediaStorageSOPClassUID = kind
    meta.MediaStorageSOPInstanceUID = uid(key)
    meta.TransferSyntaxUID = ExplicitVRLittleEndian
    data = FileDataset(str(path), {}, file_meta=meta, preamble=bytes(128))
    data.SOPClassUID = kind
    data.SOPInstanceUID = meta.MediaStorageSOPInstanceUID
    data.StudyInstanceUID = uid("study")
    data.SeriesInstanceUID = uid(sequence)
    data.Modality = modality
    data.SeriesNumber = number
    data.StudyID = "SYNTHETIC"
    data.StudyDescription = "LATTICE PHANTOM - SYNTHETIC TEST ONLY"
    data.StudyDate = "20000101"
    data.StudyTime = "000000"
    data.PatientName = "SYNTHETIC^PHANTOM"
    data.PatientID = "SYNTHETIC-CT"
    data.PatientBirthDate = ""
    data.PatientSex = ""
    data.AccessionNumber = ""
    data.ReferringPhysicianName = ""
    data.Manufacturer = "LatticeGPUStudio"
    return data


def axes(virtual=False):
    values = [(np.arange(length) - length // 2) * step
              for length, step in zip(REF_SHAPE, SPACING)]
    if virtual:
        values = [a[k:-k] for a, k in zip(values, INSET)]
    return values


def phantom_slice(x, y, z, virtual):
    """Source arrays are [row = Y, column = X]. Render one slice at a time."""
    xx, yy = x[None, :], y[:, None]
    hu = np.full((len(y), len(x)), -980, dtype=np.int16)
    inside = (xx/136)**2 + (yy/130)**2 + (z/145)**2 <= 1
    hu[inside] = -90
    hu[(np.abs(xx) <= 54) & (np.abs(yy) <= 56) & (abs(z) <= 50)] = 64
    hu[((xx+90)/24)**2 + ((yy-16)/32)**2 + ((z+10)/42)**2 <= 1] = -660
    # Three different direction markers. Only the X marker changes between
    # series so a reader using the reference CT instead of the VNC is detected.
    hu[((xx-96)/18)**2 + ((yy+8)/24)**2 + (z/30)**2 <= 1] = 860 if virtual else 920
    hu[(xx+18)**2 + (yy-96)**2 + z*z <= 20**2] = 450
    hu[(xx-18)**2 + (yy+24)**2 + (z-90)**2 <= 20**2] = 660
    scale, intercept = (2, -1100) if virtual else (1, -1024)
    pixels = ((hu.astype(np.int32)-intercept)//scale).astype("<u2")
    pixels[(xx < -132) & (yy < -132)] = 0
    return pixels, scale, intercept


def write_images(folder, virtual, *, grid=None, spacing=SPACING, render=phantom_slice, series=None):
    folder.mkdir()
    series = series or ("vnc" if virtual else "primary")
    x, y, z = axes(virtual) if grid is None else grid
    sop_ids = []
    for index, level in enumerate(z):
        # Reverse filenames and instance numbers on purpose. Only the spatial
        # tags determine slice order. The VNC series has independent SOP UIDs.
        serial = len(z)-index
        path = folder / f"image-{serial:03d}.dcm"
        item = new_file(path, CTImageStorage, f"{series}-{index}", series, "CT",
                        2 if virtual else 1)
        item.FrameOfReferenceUID = uid("frame")
        item.PositionReferenceIndicator = "PHANTOM"
        item.ImageType = ["DERIVED", "PRIMARY", "AXIAL"] + (["VNC"] if virtual else [])
        item.SeriesDescription = "SYNTHETIC VNC SUBSET" if virtual else "SYNTHETIC REFERENCE"
        item.InstanceNumber = serial
        item.PatientPosition = "HFS"
        item.ImageOrientationPatient = [1, 0, 0, 0, 1, 0]
        item.ImagePositionPatient = (CENTER + [x[0], y[0], level]).tolist()
        item.PixelSpacing = [spacing[1], spacing[0]]
        item.SliceThickness = spacing[2]
        item.Rows = len(y)
        item.Columns = len(x)
        item.SamplesPerPixel = 1
        item.PhotometricInterpretation = "MONOCHROME2"
        item.BurnedInAnnotation = "NO"
        item.BitsAllocated = 16
        item.BitsStored = 16
        item.HighBit = 15
        item.PixelRepresentation = 0
        item.PixelPaddingValue = 0
        item.RescaleType = "HU*" if virtual else "HU"
        pixels, item.RescaleSlope, item.RescaleIntercept = render(x, y, level, virtual)
        item.PixelData = pixels.tobytes()
        item.KVP = ""
        item.AcquisitionNumber = 1
        item.ContentDate = item.StudyDate
        item.ContentTime = item.StudyTime
        item.save_as(path, enforce_file_format=True)
        sop_ids.append(item.SOPInstanceUID)
    return sop_ids


def image_ref(sop):
    return sequence_item(ReferencedSOPClassUID=CTImageStorage, ReferencedSOPInstanceUID=sop)


def write_structure(folder, ids, *, levels=None, series_key="primary"):
    path = folder / "structure.dcm"
    suffix = "" if series_key == "primary" else "-" + series_key
    rt = new_file(path, RTStructureSetStorage, "rt-object" + suffix, "rt-series" + suffix, "RTSTRUCT", 3)
    rt.InstanceNumber = 1
    rt.StructureSetLabel = "SYNTHETIC"
    rt.StructureSetDate = rt.StudyDate
    rt.StructureSetTime = rt.StudyTime
    series = sequence_item(SeriesInstanceUID=uid(series_key),
                           ContourImageSequence=[image_ref(sop) for sop in ids])
    study = sequence_item(ReferencedSOPClassUID="1.2.840.10008.3.1.2.3.1",
                          ReferencedSOPInstanceUID=rt.StudyInstanceUID,
                          RTReferencedSeriesSequence=[series])
    rt.ReferencedFrameOfReferenceSequence = [
        sequence_item(FrameOfReferenceUID=uid("frame"), RTReferencedStudySequence=[study])]
    rt.StructureSetROISequence = [
        sequence_item(ROINumber=1, ReferencedFrameOfReferenceUID=uid("frame"),
                      ROIName="GTV", ROIGenerationAlgorithm="AUTOMATIC")]
    records = []
    for iz, level in enumerate(axes()[2] if levels is None else levels):
        if abs(level) > 40:
            continue
        xyz = CENTER + np.array([[-48, -40, level], [48, -40, level],
                                 [48, 40, level], [-48, 40, level]])
        records.append(sequence_item(ContourNumber=len(records)+1,
                                     ContourGeometricType="CLOSED_PLANAR",
                                     NumberOfContourPoints=len(xyz),
                                     ContourImageSequence=[image_ref(ids[iz])],
                                     ContourData=xyz.ravel().tolist()))
    rt.ROIContourSequence = [
        sequence_item(ReferencedROINumber=1, ROIDisplayColor=[64, 193, 165],
                      ContourSequence=records[::-1])]
    rt.RTROIObservationsSequence = [
        sequence_item(ObservationNumber=1, ReferencedROINumber=1,
                      RTROIInterpretedType="GTV", ROIInterpreter="")]
    rt.save_as(path, enforce_file_format=True)


def write_points(path):
    with path.open("x", encoding="utf-8", newline="") as out:
        out.write("# Markups fiducial file version = 4.11\n")
        out.write("# CoordinateSystem = LPS\n")
        out.write("# columns = id,x,y,z,ow,ox,oy,oz,vis,sel,lock,label,desc,associatedNodeID\n")
        writer = csv.writer(out, lineterminator="\n")
        for index, p in enumerate(CENTER + RELATIVE, start=1):
            writer.writerow([f"p{index}", *p, 1, 0, 0, 0, 1, 1, 0, f"Test-{index}", "", ""])


def write_mask(path):
    # Independent rectangular crop, in [Z,Y,X] storage like a historical mask.
    x, y, z = (v[k:-k] for v, k in zip(axes(), (12, 7, 8)))
    mask = ((np.abs(z[:, None, None]) <= 40) &
            (np.abs(y[None, :, None]) <= 40) &
            (np.abs(x[None, None, :]) <= 48))
    np.savez_compressed(path, x_mm=x+CENTER[0], y_mm=y+CENTER[1], z_mm=z+CENTER[2], gtv=mask)


def create(folder):
    """Only populate a fresh directory. Never merge an example with real data."""
    folder.mkdir(parents=True, exist_ok=False)
    ids = write_images(folder / "reference", virtual=False)
    write_structure(folder / "reference", ids)
    write_images(folder / "vnc", virtual=True)
    write_points(folder / "lattice.fcsv")
    write_mask(folder / "target.npz")


def prepare(folder, virtual=False, pitch=None):
    cases = folder / "cases"
    key = VNC_CASE if virtual else REF_CASE
    dest = cases / key
    audit = anatomy.extract(
        folder / ("vnc" if virtual else "reference"),
        folder / "reference", folder / "lattice.fcsv", dest,
        virtual=virtual, pitch=pitch, mask=folder / "target.npz" if virtual else None)
    manifest = anatomy.verify(dest)
    config = settings.validated(settings.example(cases, key), cases)
    if (manifest["points"] != RELATIVE.tolist() or config["points"] != RELATIVE.tolist()
            or not all(audit["material_counts"])):
        raise ValueError("方向、布点或材料核对失败。")
    return dest, audit


def main():
    parser = argparse.ArgumentParser(description="生成本机导入练习文件。全程使用数学图形，不运行模拟。")
    parser.add_argument("--output", type=Path, required=True, help="新的输出文件夹，不能已存在")
    parser.add_argument("--prepare", choices=["ct", "vnc", "both"],
                        help="同时导入普通 CT、虚拟平扫子序列或两者。省略时只生成输入。")
    parser.add_argument("--pitch", type=int, choices=[1, 3, 6], default=None,
                        help="省略时自动沿用 CT 原始网格；1 为旧版 300 mm/1 mm；3、6 仅内部旧回归")
    args = parser.parse_args()
    try:
        create(args.output)
        print("已生成两个合成影像序列、参考轮廓、七点坐标表和独立掩膜。")
        print("示例目录", args.output.resolve())
        for name in ("ct", "vnc"):
            if args.prepare in (name, "both"):
                dest, audit = prepare(args.output, virtual=name=="vnc", pitch=args.pitch)
                print("核对通过", dest, "靶区体积", round(audit["gtv_ml"], 2), "mL，",
                      len(audit["material_at_centers"]), "个球心，",
                      sum(v > 0 for v in audit["material_counts"]), "种材料。")
    except FileExistsError:
        parser.exit(2, "目录已存在，请换一个未使用的输出目录。\n")
    except (OSError, ValueError, RuntimeError) as exc:
        parser.exit(2, f"生成或导入示例失败。{exc}\n")


if __name__ == "__main__":
    main()
