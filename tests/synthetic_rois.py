"""Small synthetic multi-GTV RTSTRUCT. No external images are read."""
from __future__ import annotations

import copy
import csv

import numpy as np
import pydicom

import synthetic_ct as demo


def create(folder, *, overlap=False, sparse=False, hint=None, cross=False):
    demo.create(folder)
    image = folder / "reference"
    path = image / "structure.dcm"
    rt = pydicom.dcmread(path)
    base = [rt.StructureSetROISequence[0], rt.ROIContourSequence[0], rt.RTROIObservationsSequence[0]]
    rt.StructureSetROISequence, rt.ROIContourSequence, rt.RTROIObservationsSequence = [], [], []
    for number, (name, role, x0, x1) in enumerate([
            ("GTV-A", "GTV", -54., 54. if cross else 24. if overlap else -6.),
            ("GTV-B", "GTV", -8. if cross else 6., 8. if cross else 54.),
            ("Central", "ORGAN", -12., 12.),
            ("Distant", "ORGAN", 66., 90.),
            ("Edge", "ORGAN", 144., 174.)], 1):
        entry, roi, observation = copy.deepcopy(base)
        entry.ROIName, entry.ROINumber = name, number
        roi.ReferencedROINumber = number
        observation.ReferencedROINumber = observation.ObservationNumber = number
        observation.RTROIInterpretedType = role
        for record in roi.ContourSequence:
            points = np.array(record.ContourData, dtype=float).reshape(-1, 3)
            points[:, 0] = demo.CENTER[0] + np.array([x0, x1, x1, x0])
            record.ContourData = points.ravel().tolist()
        rt.StructureSetROISequence.append(entry)
        rt.ROIContourSequence.append(roi)
        rt.RTROIObservationsSequence.append(observation)
    rt.save_as(path, enforce_file_format=True)
    points = folder / "multi.fcsv"
    with points.open("x", encoding="utf-8", newline="") as stream:
        stream.write("# CoordinateSystem = LPS\n")
        stream.write("# columns = id,x,y,z,ow,ox,oy,oz,vis,sel,lock,label,desc,associatedNodeID\n")
        out = csv.writer(stream)
        centers = [-30.,0.,30.] if cross else [-15.,15.] if sparse else [-45.,-15.,15.,45.]
        for i, x in enumerate(centers, 1):
            desc = "GTV=GTV-B" if cross and x == 0 else hint if x == 15 and hint else ""
            out.writerow([f"p{i}", *(demo.CENTER+[x,0.,0.]), 1,0,0,0,1,1,0,f"P{i}",desc,""])
    return dict(image=image, reference=image, landmarks=points, roi="GTV-A",
                targets=["GTV-B"], organs=["Central", "Distant", "Edge"])


def at_scan_edges(folder):
    """Name-only targets, two edge organs and a counter-wound inner contour."""
    args = create(folder)
    path = args["image"] / "structure.dcm"
    ds = pydicom.dcmread(path)
    del ds.RTROIObservationsSequence
    for entry, name in zip(ds.StructureSetROISequence, ("CTV", "PTV", "Body", "Esophagus", "BowelBag")):
        entry.ROIName = name
    template = ds.ROIContourSequence[0].ContourSequence[0]
    z = demo.axes()[2]

    def ring(idx, w, h, inner=False):
        record = copy.deepcopy(template)
        record.ContourNumber = idx+1+(len(z) if inner else 0)
        record.ContourImageSequence = [demo.image_ref(demo.uid(f"primary-{idx}"))]
        xyz = demo.CENTER + np.array([[-w,-h,z[idx]], [w,-h,z[idx]], [w,h,z[idx]], [-w,h,z[idx]]])
        record.ContourData = (xyz[::-1] if inner else xyz).ravel().tolist()
        return record

    ds.ROIContourSequence[2].ContourSequence = [ring(i, 183., 180.) for i in range(len(z))]
    ds.ROIContourSequence[3].ContourSequence = [ring(i, 12., 8.) for i in range(len(z)-13, len(z))]
    ds.ROIContourSequence[4].ContourSequence = [ring(19, 12., 8., True), ring(19, 60., 48.),
                                             ring(20, 60., 48.)]
    ds.save_as(path)
    return args["image"], path
