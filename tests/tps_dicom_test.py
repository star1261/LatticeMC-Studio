"""Synthetic folder to workstation checks. No patient data or particle transport."""
from pathlib import Path
import shutil
import sys
import tempfile
import unittest

import pydicom
from pydicom import uid

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE)]
import dicom_folder
from dicom_folder_test import ref
import import_case
import layout_api
import roi_picker
import synthetic_ct as ct
import synthetic_rois
import workbench


class WorkstationImport(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.data = Path(tmp.name) / "workstation"
        self.folder = Path(tmp.name) / "export"
        self.folder.mkdir()
        images, rs = synthetic_rois.at_scan_edges(Path(tmp.name) / "source")
        self.images = self.folder / "images"
        self.images.mkdir()
        for image in images.glob("image-*.dcm"):
            shutil.copyfile(image, self.images / image.name)
        self.rs = rs

    def chain(self, key, day):
        # Sort the plans and structure sets in opposite orders. All displayed
        # labels are identical, so only explicit instance references work.
        rs = pydicom.dcmread(self.rs)
        rs.SOPInstanceUID = ct.uid("rs-" + key)
        rs.StructureSetLabel = "REMOVED"
        rs.save_as(self.folder / ("RTST-" + key), enforce_file_format=True)
        rp = self.folder / f"plan-{3-day}"
        plan = ct.new_file(rp, uid.RTPlanStorage, "rp-" + key, "plan-" + key, "RTPLAN", 4)
        plan.RTPlanLabel = "REMOVED"
        plan.RTPlanDate = f"2000010{day}"
        plan.ReferencedStructureSetSequence = [ref(uid.RTStructureSetStorage, "rs-" + key)]
        plan.save_as(rp, enforce_file_format=True)
        rd = self.folder / ("dose-" + key)
        dose = ct.new_file(rd, uid.RTDoseStorage, "rd-" + key, "dose-" + key, "RTDOSE", 5)
        dose.DoseUnits = "GY"
        dose.NumberOfFrames = day
        dose.ReferencedStructureSetSequence = [ref(uid.RTStructureSetStorage, "rs-" + key)]
        dose.ReferencedRTPlanSequence = [ref(uid.RTPlanStorage, "rp-" + key)]
        dose.save_as(rd, enforce_file_format=True)

    def test_two_direct_reference_chains_share_one_ct(self):
        shutil.copytree(self.images, self.folder / "second-export")
        self.chain("A", 1)
        self.chain("B", 2)
        inventory = dicom_folder.discover(self.folder)
        self.assertEqual(inventory.duplicates, ct.REF_SHAPE[2])
        self.assertEqual(inventory.counts, dict(CT=ct.REF_SHAPE[2], RTSTRUCT=2, RTPLAN=2, RTDOSE=2))
        self.assertEqual(len(inventory.choices), 2)
        self.assertEqual(len({c.ct for c in inventory.choices}), 1)
        rows = {row.key: row for row in inventory.rows}
        for day, key in enumerate(("A", "B"), 1):
            choice, = [c for c in inventory.choices if c.structure.path.name == "RTST-" + key]
            plan, = [r for r in inventory.rows if r.kind == "RTPLAN" and f"2000010{day}" in r.caption]
            dose, = [r for r in inventory.rows if r.kind == "RTDOSE" and f"{day} 层" in r.caption]
            self.assertEqual(rows[choice.rs].links, (choice.ct,))
            self.assertEqual(plan.links, (choice.rs,))
            self.assertCountEqual(dose.links, (choice.rs, plan.key))
        # A missing reference must not be repaired by guessing the other plan.
        bad = self.folder / "dose-A"
        ds = pydicom.dcmread(bad)
        ds.ReferencedRTPlanSequence = [ref(uid.RTPlanStorage, "missing")]
        ds.save_as(bad)
        rescanned = dicom_folder.discover(self.folder)
        broken, = [r for r in rescanned.rows if r.kind == "RTDOSE" and "1 层" in r.caption]
        self.assertTrue(broken.issue)
        original, = [c for c in rescanned.choices if c.structure.path.name == "RTST-A"]
        self.assertEqual(broken.links, (original.rs,))
        good, = [r for r in rescanned.rows if r.kind == "RTDOSE" and "2 层" in r.caption]
        self.assertFalse(good.issue)
        self.assertEqual(len(rescanned.choices), 2)

    def test_pure_ct_then_name_only_structures_in_workstation(self):
        view, = dicom_folder.discover(self.folder).choices
        bare, created, points = import_case.prepare(self.data, image=self.folder, selection=view)
        self.assertEqual((created, points), (True, 0))
        self.chain("A", 1)
        paired, = dicom_folder.discover(self.folder).choices
        primary, targets, organs = roi_picker.suggest(paired.entries)
        self.assertEqual((primary, targets, organs), ("PTV", ["CTV"], ["Body", "Esophagus", "BowelBag"]))
        key, created, points = import_case.prepare(self.data, image=self.folder, selection=paired,
            structure=paired.structure.path, roi=primary, targets=targets, organs=organs)
        self.assertNotEqual(key, bare)
        self.assertEqual((created, points), (True, 0))
        app = workbench.Studio(self.data)
        self.addCleanup(setattr, app, "layout_slices", None)
        self.assertTrue(app.case(bare)["read_only"])
        self.assertFalse((app.cases / bare / "case.json").exists())
        with self.assertRaisesRegex(ValueError, "仅可浏览"):
            layout_api.action(app, dict(case_id=bare, action="new"))
        # Switching from a paired CT back to the identical pixels without
        # structures must drop both the mask cache and all displayed names.
        for case in (key, bare, key):
            preview = layout_api.action(app, dict(case_id=case, action="preview"))
            self.assertEqual([t["name"] for t in preview["targets"]], [primary, *targets] if case == key else [])
            self.assertEqual([o["name"] for o in preview["organs"]], organs if case == key else [])
            self.assertEqual(len(preview["volume"]), 6 if case == key else 1)
        self.assertFalse(list(app.results.iterdir()))


if __name__ == "__main__":
    unittest.main()
