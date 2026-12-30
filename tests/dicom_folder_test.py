"""Synthetic, nested DICOM exports only. No working data or radiation transport."""
import json
from pathlib import Path
import shutil
import sys
import tempfile
import unittest
from unittest.mock import patch

import pydicom
from pydicom import uid

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE)]
import anatomy
import dicom_folder as folders
import import_case
import synthetic_ct as fixture
import synthetic_rois


def ref(sop, key):
    return fixture.sequence_item(ReferencedSOPClassUID=sop, ReferencedSOPInstanceUID=fixture.uid(key))


def objects(root):
    rt = root/"医院导出"/"放疗"
    rt.mkdir(parents=True)
    (root/"reference"/"structure.dcm").rename(rt/"strange.raw")
    definitions = [
        ("plan", "RTPLAN", uid.RTPlanStorage), ("dose", "RTDOSE", uid.RTDoseStorage),
        ("ion", "RTPLAN", uid.RTIonPlanStorage), ("image", "RTIMAGE", uid.RTImageStorage),
        ("record", "RTRECORD", uid.RTBeamsTreatmentRecordStorage),
        ("reg", "REG", uid.SpatialRegistrationStorage), ("mr", "MR", uid.MRImageStorage),
        ("seg", "SEG", uid.SegmentationStorage), ("pt", "PT", uid.PositronEmissionTomographyImageStorage),
    ]
    for i, (key, mod, sop) in enumerate(definitions):
        path = rt/key
        obj = fixture.new_file(path, sop, key, key+"-series", mod, 30+i)
        obj.FrameOfReferenceUID = fixture.uid("frame")
        if mod == "RTPLAN":
            obj.RTPlanLabel = key.upper()
            obj.ReferencedStructureSetSequence = [ref(uid.RTStructureSetStorage, "rt-object")]
        elif mod in ("RTDOSE", "RTIMAGE", "RTRECORD"):
            obj.ReferencedRTPlanSequence = [ref(uid.RTPlanStorage, "plan")]
            if mod == "RTDOSE":
                obj.DoseUnits, obj.DoseSummationType, obj.DoseType = "GY", "PLAN", "PHYSICAL"
                obj.NumberOfFrames = 12
                obj.PixelData = bytes(256)
        obj.save_as(path, enforce_file_format=True)
    return rt


def rewrite(path, operation):
    ds = pydicom.dcmread(path)
    operation(ds)
    ds.save_as(path, enforce_file_format=True)


class FolderTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)/"patient"
        self.data = self.root.parent/"private"
        fixture.create(self.root)
        self.rt = objects(self.root)

    def scan(self):
        return folders.discover(self.root)

    def test_nested_mixed_export_and_identical_pixels(self):
        original = self.root/"reference"
        mix = self.root/"other"
        mix.mkdir()
        for i, path in enumerate(sorted(original.glob("*.dcm"))):
            if i % 2:
                path.rename(mix/f"not-ct-{i}.bin")
        for path in (self.root/"vnc").glob("*.dcm"):
            path.rename(mix/("extra-"+path.name))
        shutil.copyfile(next(original.glob("*.dcm")), self.root/"duplicate.ima")
        (mix/"notes.dcm").write_bytes(b"not a valid DICOM")
        (mix/"readme").write_text("other file", "utf8")
        with patch("dicom_folder.pydicom.dcmread", wraps=pydicom.dcmread) as read:
            result = self.scan()
            self.assertTrue(all(c.kwargs.get("stop_before_pixels") for c in read.call_args_list))
        self.assertEqual(result.duplicates, 1)
        self.assertEqual(result.unreadable, 1)
        self.assertEqual(result.counts["CT"], 70)
        self.assertEqual(len(result.choices), 1)
        choice, = result.choices
        self.assertEqual(len(choice.images), 39)
        self.assertEqual(choice.suggested_primary(), "GTV")
        self.assertEqual(result.counts["RTPLAN"], 2)
        for kind in ("RTSTRUCT", "RTDOSE", "RTIMAGE", "RTRECORD", "SEG", "REG", "MR", "PT"):
            self.assertEqual(result.counts[kind], 1)
        rows = {r.key: r for r in result.rows}
        dose = next(r for r in rows.values() if r.kind == "RTDOSE")
        self.assertIn("GY", dose.caption)
        plan = rows[dose.links[0]]
        self.assertEqual(plan.kind, "RTPLAN")
        self.assertEqual(plan.links, (choice.rs,))
        self.assertEqual(rows[choice.rs].links, (choice.ct,))
        key, created, points = import_case.prepare(self.data, image=self.root, selection=choice,
                                                    structure=choice.structure.path)
        self.assertTrue(created)
        self.assertEqual(points, 0)
        case = self.data/"cases"/key
        summary = anatomy.verify(case)
        self.assertTrue(summary["layout_pending"])
        self.assertEqual(summary["ct"], list(fixture.REF_SHAPE))
        flat = self.root.parent/"flat"
        fixture.create(flat)
        self.assertEqual(import_case.prepare(self.data, image=flat/"reference"), (key, False, 0))
        for file in case.glob("*.json"):
            contents = file.read_text("utf8")
            for token in ("SYNTHETIC-CT", fixture.uid("rt-object"), fixture.uid("plan"), str(self.root)):
                self.assertNotIn(token, contents)

    def test_original_axial_without_unit_imports_like_explicit_hu(self):
        def prepare(root):
            choice, = self.scan().choices
            key, created, _ = import_case.prepare(root, image=self.root, selection=choice,
                                                  structure=choice.structure.path)
            self.assertTrue(created)
            case = root/"cases"/key
            anatomy.verify(case)
            return case

        explicit = prepare(self.data)
        paths = sorted((self.root/"reference").glob("image-*.dcm"))
        self.assertTrue(paths)
        for path in paths:
            ds = pydicom.dcmread(path)
            ds.ImageType = ["ORIGINAL", "PRIMARY", "AXIAL", "CT"]
            del ds.RescaleType
            ds.save_as(path)
        before = [anatomy.digest_file(p) for p in paths]
        implicit = prepare(self.root.parent/"implicit")
        self.assertEqual(before, [anatomy.digest_file(p) for p in paths])
        for name in ("scan.i16", "ct-material.u8", "gtv.bits", "preview.png"):
            self.assertEqual((explicit/name).read_bytes(), (implicit/name).read_bytes(), name)
        self.assertEqual(anatomy.verify(implicit)["geometry"], anatomy.verify(explicit)["geometry"])
        audit = json.loads((implicit/"audit.json").read_bytes())
        self.assertEqual(audit["unit"], "HU")
        self.assertEqual(audit["implicit_hu_slices"], len(paths))
        self.assertFalse(audit["virtual"])

        # One ambiguous slice must block publication even if the others qualify.
        rewrite(paths[-1], lambda ds: setattr(ds, "MultienergyCTAcquisition", "YES"))
        blocked = self.root.parent/"blocked"
        with self.assertRaisesRegex(ValueError, "无法确认 HU") as exc:
            prepare(blocked)
        self.assertIn("多能量", import_case.safe_reason(exc.exception))
        self.assertFalse(list((blocked/"cases").iterdir()))

    def test_multiple_structure_sets_do_not_reassign_plan(self):
        alternate = self.rt/"alternate"
        alt = pydicom.dcmread(self.rt/"strange.raw")
        alt.SOPInstanceUID = fixture.uid("other-structure")
        alt.StructureSetLabel = "SECOND"
        alt.save_as(alternate, enforce_file_format=True)
        result = self.scan()
        self.assertEqual(len(result.choices), 2)
        original = next(c for c in result.choices if c.structure.path.name == "strange.raw")
        for row in result.rows:
            if row.kind == "RTPLAN":
                self.assertEqual(row.links, (original.rs,))

    def test_unmatched_dose_and_different_patient(self):
        rewrite(self.rt/"dose", lambda d: setattr(d, "ReferencedRTPlanSequence", [ref(uid.RTPlanStorage, "lost")]))
        rewrite(self.rt/"plan", lambda d: setattr(d, "PatientID", "NOT-SAME"))
        result = self.scan()
        self.assertEqual(len(result.choices), 1)
        for r in result.rows:
            if r.kind in ("RTDOSE", "RTIMAGE", "RTRECORD") or r.kind == "RTPLAN" and "离子" not in r.caption:
                self.assertTrue(r.issue, r)
                self.assertFalse(r.links, r)

    def test_incomplete_or_wrong_series_is_not_paired(self):
        rs = self.rt/"strange.raw"
        orig = rs.read_bytes()
        def bad_image(ds):
            ds.ROIContourSequence[0].ContourSequence[0].ContourImageSequence = [fixture.image_ref(fixture.uid("missing"))]
        def bad_frame(ds):
            ds.ReferencedFrameOfReferenceSequence[0].FrameOfReferenceUID = fixture.uid("different")
        def bad_series(ds):
            ref = ds.ReferencedFrameOfReferenceSequence[0].RTReferencedStudySequence[0]
            ref.RTReferencedSeriesSequence[0].SeriesInstanceUID = fixture.uid("other")
        for operation in (bad_image, bad_frame, bad_series, lambda d: setattr(d, "PatientID", "OTHER")):
            rs.write_bytes(orig)
            rewrite(rs, operation)
            self.assertFalse(self.scan().choices)
        rs.write_bytes(orig)
        next((self.root/"reference").glob("image-*.dcm")).rename(self.root.parent/"missing")
        self.assertFalse(self.scan().choices)

    def test_conflicting_duplicates_block_only_the_affected_series(self):
        duplicate = self.rt/"conflicting.dcm"
        shutil.copyfile(next((self.root/"reference").glob("image-*.dcm")), duplicate)
        rewrite(duplicate, lambda d: setattr(d, "RescaleIntercept", -2048))
        result = self.scan()
        self.assertEqual(result.conflicts, 1)
        self.assertFalse(result.choices)

    def test_stale_files_and_wrong_pair_rejected_before_publish(self):
        c, = self.scan().choices
        with self.assertRaisesRegex(ValueError, "扫描记录"):
            import_case.prepare(self.data, image=self.root, selection=c, structure=self.rt/"plan")
        with c.images[0].path.open("ab") as stream:
            stream.write(b"changed")
        with self.assertRaisesRegex(ValueError, "重新扫描"):
            import_case.prepare(self.data, image=self.root, selection=c, structure=c.structure.path)
        self.assertEqual(list((self.data/"cases").iterdir()), [])

    def test_ct_or_plan_only_and_cancel(self):
        ct,=folders.discover(self.root/"reference").choices
        self.assertIsNone(ct.structure)
        self.assertEqual(ct.entries,())
        ct.verify()
        with self.assertRaises(ValueError):
            import_case.prepare(self.data,image=ct.root,selection=ct,landmarks="points.fcsv")
        only = folders.discover(self.rt)
        self.assertEqual(only.counts["RTPLAN"], 2)
        self.assertFalse(only.choices)
        with self.assertRaises(InterruptedError):
            folders.discover(self.root, cancelled=lambda: True)

    def test_multitarget_prefills_roles_for_confirmation(self):
        root = self.root.parent/"multi"
        sample = synthetic_rois.create(root)
        c, = folders.discover(root).choices
        self.assertEqual(c.suggested_primary(), sample["roi"])
        self.assertEqual(len(c.entries), 5)
        key, _, _ = import_case.prepare(self.data, image=root, structure=c.structure.path,
                                        selection=c, roi=sample["roi"], targets=sample["targets"],
                                        organs=sample["organs"])
        meta = anatomy.verify(self.data/"cases"/key)
        self.assertEqual(len(meta["structures"]["items"]), 5)


if __name__ == "__main__":
    unittest.main()
