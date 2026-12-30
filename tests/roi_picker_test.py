"""Selection is local and explicit, invalid RTSTRUCT entries cannot be applied."""
from pathlib import Path
import shutil
import sys
import tempfile
import unittest

import pydicom

sys.path.insert(0, str(Path(__file__).resolve().parent))
import synthetic_rois
import roi_picker as rp


class SelectionTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(cls.tmp.cleanup)
        cls.case = synthetic_rois.create(Path(cls.tmp.name)/"case")
        cls.image = cls.case["image"]
        cls.path = cls.image/"structure.dcm"
        cls.entries = rp.discover(file=cls.path)

    def test_automatic_and_explicit(self):
        self.assertEqual(self.entries, rp.discover(folder=self.image))
        self.assertTrue(all(e.contours == 9 and not e.issue for e in self.entries))
        self.assertEqual([e.kind for e in self.entries], ["GTV"]*2+["ORGAN"]*3)
        with tempfile.TemporaryDirectory() as temp:
            for k in range(2):
                shutil.copyfile(self.path, Path(temp)/f"{k}.dcm")
            with self.assertRaisesRegex(ValueError, "多份"):
                rp.discover(folder=Path(temp))
            self.assertEqual(self.entries, rp.discover(file=Path(temp)/"0.dcm"))

    def test_suggestions_do_not_rename_or_include_helpers(self):
        def entries(*names):
            return [rp.Entry(n, i, "", 10) for i, n in enumerate(names)]
        rows = entries("CTV","PTV","Bladder","Kidney_L","BowelBag","Body","Esophagus","BoneMarrow",
                       "Bowel_Alt","脊髓","左肾","PTV_Ring","PTV+5mm","PTV-CTV","Unknown","zPTV")
        self.assertEqual(rp.suggest(rows), ("PTV", ["CTV"], [e.name for e in rows[2:11]]))
        other = entries("PTV_60Gy", "GTVp1", "GTVnd-L", "itv", "靶区2")
        self.assertEqual(rp.suggest(other), ("GTVp1", ["PTV_60Gy","GTVnd-L","itv","靶区2"], []))
        self.assertEqual(rp.suggest(entries("Bowel","肺")), ("", [], ["Bowel","肺"]))
        self.assertEqual(rp.suggest(self.entries), ("GTV-A", ["GTV-B"], ["Central","Distant","Edge"]))
        self.assertEqual(rp.suggest([rp.Entry("Structure",1,"GTV",3),rp.Entry("Outer",2,"EXTERNAL",3),
            rp.Entry("GTV",3,"ORGAN",4),rp.Entry("PTV",4,"GTV / CTV",4),
            rp.Entry("Heart",5,"ORGAN",2,"名称或编号重复"),rp.Entry("PTV_ring",6,"PTV",5)]),
            ("Structure", [], ["Outer"]))

    def test_no_implicit_roles(self):
        r = rp.Roles(self.entries, "GTV", [], [])
        self.assertFalse(r.roles)
        with self.assertRaises(ValueError):
            r.output()
        with self.assertRaises(ValueError):
            r.assign([0, 1], rp.PRIMARY)
        r.assign([1], rp.PRIMARY)
        r.assign([4, 3, 2], rp.ORGAN)
        r.assign([0], rp.PRIMARY)
        self.assertEqual(r.output(), ("GTV-A", ["GTV-B"], ["Edge", "Distant", "Central"]))
        r.assign([4], rp.NONE)
        self.assertEqual(rp.Roles(self.entries, "gtV-a", ["gtv-b"], ["distant", "central"]).output(), r.output())
        r.assign([0], rp.NONE)
        with self.assertRaises(ValueError):
            r.output()

    def test_structures_with_ambiguous_names_or_incomplete_contours(self):
        rt = pydicom.dcmread(self.path)
        rt.StructureSetROISequence[1].ROIName = "gtv-a"
        rt.ROIContourSequence[2].ContourSequence = []
        rt.ROIContourSequence[3].ContourSequence[0].ContourGeometricType = "POINT"
        del rt.ROIContourSequence[4].ContourSequence[0].ContourImageSequence
        bad = rp.catalogue(rt)
        self.assertTrue(all(e.issue for e in bad))
        r = rp.Roles(bad, "GTV-A", [], ["Edge"])
        self.assertFalse(r.roles)
        for i in range(len(bad)):
            with self.assertRaises(ValueError):
                r.assign([i], rp.PRIMARY)

    def test_cannot_apply_mixed_valid_invalid_batch(self):
        rt = pydicom.dcmread(self.path)
        rt.StructureSetROISequence[2].ROIName = "A;B"
        r = rp.Roles(rp.catalogue(rt), "GTV-A", [], [])
        with self.assertRaises(ValueError):
            r.assign([3, 2], rp.ORGAN)
        self.assertEqual(r.output(), ("GTV-A", [], []))
