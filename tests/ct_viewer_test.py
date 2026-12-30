"""Synthetic DICOM -> offline view. Never requires a private study."""
import base64
import hashlib
import json
from pathlib import Path
import re
import sys
import tempfile
import threading
from http.client import HTTPConnection
import unittest
import zlib

import numpy as np
import pydicom

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE)]
import anatomy
import ct_viewer
import synthetic_ct as synthetic
import synthetic_rois
import server
import workbench
import layout_design
import layout_model
import layout_store


def decode_html(page):
    meta = json.loads(re.search(rb'<script id="volume" type="application/json">(.*?)</script>', page)[1])
    data = [bytearray() for _ in meta["hashes"]]
    for idx, b64 in re.findall(rb'data-part="(\d+)">([A-Za-z0-9+/=]+)</script>', page):
        data[int(idx)].extend(zlib.decompress(base64.b64decode(b64, validate=True)))
    if [hashlib.sha256(chunk).hexdigest() for chunk in data] != meta["hashes"]:
        raise ValueError("invalid packed data")
    return meta, data


class OfflineSlices(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name) / "fixture"
        synthetic.create(self.root)
        self.ct = self.root / "reference"
        self.rs = self.ct / "structure.dcm"

    def test_native_coordinates_pixels_masks_and_identity(self):
        scan = anatomy.Scan(self.ct)
        mask = anatomy.check_roi(scan, scan.contours("GTV", native=True))
        view = ct_viewer.from_dicom(self.ct, self.rs, ["GTV"])
        page = view.html()
        for s in [scan.frame, scan.base.StudyInstanceUID, scan.base.SeriesInstanceUID, str(self.ct)]:
            self.assertNotIn(str(s).encode(), page)
        meta, data = decode_html(page)
        self.assertEqual(meta["shape"], list(scan.shape))
        self.assertEqual(meta["spacing"], list(scan.step))
        self.assertEqual(meta["first"], [a[0] for a in scan.axes])
        self.assertEqual(meta["levels"], scan.z.tolist())
        np.testing.assert_array_equal(np.frombuffer(data[0], meta["dtype"]).reshape(scan.shape[::-1]),
                                      scan.intensities(False))
        r = meta["rois"][0]
        self.assertEqual(set(map(int, r["polygons"])), set(np.where(mask.any(axis=(1, 2)))[0]))
        crop = np.frombuffer(data[1], "u1").reshape(r["size"][::-1])
        recovered = np.zeros_like(mask)
        spans = [slice(a, a+n) for a, n in zip(r["start"], r["size"])]
        recovered[tuple(spans[::-1])] = crop
        np.testing.assert_array_equal(mask, recovered)
        self.assertTrue(recovered[tuple(meta["focus"][::-1])])

    def test_mixed_explicit_and_implicit_hu_agree_with_import(self):
        for i, (_, path) in enumerate(anatomy.Scan(self.ct).planes):
            ds = pydicom.dcmread(path)
            ds.ImageType = ["ORIGINAL", "PRIMARY", "AXIAL"]
            if i % 2:
                del ds.RescaleType
                ds.MultienergyCTAcquisition = "NO"
            ds.save_as(path)
        view = ct_viewer.from_dicom(self.ct)
        scan = anatomy.Scan(self.ct)
        self.assertEqual(view.info["unit"], "HU")
        np.testing.assert_array_equal(view.buffers[0].reshape(scan.shape[::-1]), scan.intensities(False))

    def test_no_assumed_hu_and_no_transport_bypass(self):
        for _, path in anatomy.Scan(self.ct).planes:
            ds = pydicom.dcmread(path)
            del ds.RescaleType
            ds.RescaleIntercept = "-1000.5"
            ds.PatientName = "Example^DoNotEmit"
            ds.save_as(path)
        view = ct_viewer.from_dicom(self.ct)
        self.assertEqual(view.info["unit"], "")
        self.assertEqual(view.info["dtype"], "<f4")
        self.assertNotIn(b"DoNotEmit", view.html())
        self.assertTrue((np.mod(view.buffers[0], 1) == .5).all())
        with self.assertRaises(ValueError):
            anatomy.Scan(self.ct).intensities(False)

    def test_wrong_reference_and_annotation_are_rejected(self):
        ds = pydicom.dcmread(self.rs)
        ds.ROIContourSequence[0].ContourSequence[0].ContourImageSequence[0].ReferencedSOPInstanceUID = "1.2.3"
        ds.save_as(self.rs)
        with self.assertRaises(ValueError):
            ct_viewer.from_dicom(self.ct, self.rs, ["GTV"])
        _, path = anatomy.Scan(self.ct).planes[0]
        img = pydicom.dcmread(path)
        img.BurnedInAnnotation = "YES"
        img.save_as(path)
        with self.assertRaises(ValueError):
            ct_viewer.from_dicom(self.ct)

    def test_workbench_viewer_and_existing_axial_route(self):
        case = self.root / "cases" / "ctdemo"
        args = synthetic_rois.create(self.root / "multiple")
        anatomy.extract(destination=case, **args)
        app = workbench.Studio(self.root)
        with server.LocalServer(app) as http:
            loop = threading.Thread(target=http.serve_forever, kwargs={"poll_interval": .05}, daemon=True)
            loop.start()
            def get(path):
                conn = HTTPConnection(server.HOST, http.server_port, timeout=10)
                try:
                    conn.request("GET", http.prefix+"cases/ctdemo/"+path)
                    res = conn.getresponse()
                    return res.status, res.headers, res.read()
                finally:
                    conn.close()
            try:
                status, headers, body = get("view.html")
                self.assertEqual(status, 200)
                self.assertEqual(headers["Cache-Control"], "no-store")
                meta, _ = decode_html(body)
                self.assertEqual(len(meta["rois"]), len(anatomy.verify(case)["structures"]["items"]))
                self.assertTrue(get("z/0.png")[2].startswith(b"\x89PNG"))
                ctx=layout_design.Context(case)
                p=layout_model.initial(case.name,ctx.meta,ctx.sha)
                p["spheres"][0]["diameter_mm"]=8.
                saved=layout_store.save(ctx,p)
                saved["spheres"][0]["diameter_mm"]=6.
                saved["spheres"].reverse()
                updated=layout_store.save(ctx,saved)
                def selected(rev):
                    status,_,body=get(f'plan/{updated["id"]}/{rev}/view.html')
                    self.assertEqual(status,200)
                    return decode_html(body)[0]
                current,initial=selected(2),selected(1)
                self.assertEqual(current["revision"],2)
                self.assertEqual(initial["radii"][0],4.)
                self.assertEqual(current["radii"][-1],3.)
                self.assertEqual(current["points"],initial["points"][::-1])
                self.assertEqual(current["hashes"],meta["hashes"])
                self.assertEqual(initial["hashes"],meta["hashes"])
                with (case / "case.json").open("ab") as f:
                    f.write(b" ")
                self.assertEqual(get("view.html")[0], 400)
            finally:
                http.shutdown()
                loop.join(2)

    def test_verified_case_matches_original(self):
        case, _ = synthetic.prepare(self.root)
        src = ct_viewer.from_dicom(self.ct, self.rs, ["GTV"])
        view = ct_viewer.from_case(case)
        self.assertEqual(view.info["source"], "native")
        self.assertEqual(view.info["first"], src.info["first"])
        for left, right in zip(view.buffers, src.buffers):
            np.testing.assert_array_equal(left, right)
        np.testing.assert_allclose(view.info["points"][0], (np.asarray(synthetic.REF_SHAPE)-1)/2)
        with (case/"scan.i16").open("ab") as stream:
            stream.write(b"X")
        with self.assertRaises(ValueError):
            ct_viewer.from_case(case)


if __name__ == "__main__":
    unittest.main()
