"""Offline tests of the synthetic CT importer. No patient data or transport."""
from __future__ import annotations

import copy
import itertools
from pathlib import Path
import shutil
import struct
import sys
import tempfile
import unittest

import numpy as np
from PIL import Image
import pydicom

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import synthetic_ct as demo
from synthetic_ct import anatomy, settings


def sample(path, offset, kind):
    """Read a single binary sample without using the importer's reshape code."""
    width = struct.calcsize(kind)
    with path.open("rb") as stream:
        stream.seek(offset * width)
        return struct.unpack(kind, stream.read(width))[0]


def offset(point, pitch=1):
    # The containing cell for the centre (x+.5,y+.5,z+.5) on the 1 mm lattice.
    x, y, z = ((a+150)//pitch for a in point)
    side = 300//pitch
    return (x*side+y)*side+z


def mask_bit(path, point):
    index = offset(point)
    return (sample(path, index//8, "B") >> (index % 8)) & 1


class SyntheticImport(unittest.TestCase):
    """A new isolated folder is used per method. All edits are to test copies."""

    @classmethod
    def setUpClass(cls):
        holder = tempfile.TemporaryDirectory(prefix="studio-synthetic-ct-")
        cls.addClassCleanup(holder.cleanup)
        cls.folder = Path(holder.name)
        cls.inputs = cls.folder / "fixture"
        demo.create(cls.inputs)
        cls.reference = cls.inputs / "reference"
        cls.vnc = cls.inputs / "vnc"
        cls.points = cls.inputs / "lattice.fcsv"

    def setUp(self):
        holder = tempfile.TemporaryDirectory(prefix="sample-", dir=self.folder)
        self.addCleanup(holder.cleanup)
        self.work = Path(holder.name)

    def clone(self, source, *, edit=None, skip=None):
        """Build a separate test directory without writing to the fixture."""
        path = self.work / ("variant-" + str(len(list(self.work.iterdir()))))
        path.mkdir()
        for item in sorted(source.glob("*.dcm")):
            if skip and skip(item.name):
                continue
            out = path / item.name
            if edit is None:
                shutil.copyfile(item, out)
            else:
                ds = pydicom.dcmread(item)
                edit(item.name, ds)
                ds.save_as(out, enforce_file_format=True)
        return path

    def reject(self, reason, *, model=None, reference=None, points=None, virtual=False, mask=None):
        output = self.work / "rejected"
        reference = reference or self.reference
        with self.assertRaisesRegex(ValueError, reason):
            anatomy.extract(model or reference, reference, points or self.points, output,
                            virtual=virtual, mask=mask, pitch=3)
        self.assertFalse(output.exists(), "invalid geometry must not leave a prepared case")

    def test_reproducible(self):
        other = self.work / "second"
        demo.create(other)

        def manifest(base):
            return {p.relative_to(base): settings.sha(p) for p in base.rglob("*") if p.is_file()}

        self.assertEqual(len(manifest(other)), 73)
        self.assertEqual(manifest(self.inputs), manifest(other))
        with self.assertRaises(FileExistsError):
            demo.create(other)
        self.assertEqual(manifest(self.inputs), manifest(other))

    def test_slice_order_and_axes(self):
        raw = anatomy.Scan(self.reference)
        vnc = anatomy.Scan(self.vnc)
        self.assertEqual(raw.shape, (61, 45, 39))
        self.assertEqual(vnc.shape, (53, 39, 31))
        self.assertEqual(raw.step, (6, 8, 10))
        self.assertEqual([file.name for _, file in raw.planes],
                         [f"image-{i:03d}.dcm" for i in range(39, 0, -1)])
        self.assertEqual(raw.check_frame(vnc), (slice(4, 57), slice(3, 42), slice(4, 35)))
        self.assertFalse(set(raw.ids).intersection(vnc.ids))
        self.assertEqual([a[len(a)//2] for a in vnc.axes], [37.5, -52.25, 68.75])
        self.assertEqual(len(raw.contours()), 9)

    def positive(self, virtual, pitch, key):
        # Run both data paths through the actual importer and the production
        # case integrity checks. The reference route omits the optional cache.
        cases = self.work / "cases"
        output = cases / key
        audit = anatomy.extract(self.vnc if virtual else self.reference, self.reference,
                                self.points, output, virtual=virtual, pitch=pitch,
                                mask=self.inputs / "target.npz" if virtual else None)
        info = anatomy.verify(output)
        self.assertEqual(info, settings.read(output / "case.json"))
        self.assertEqual(info["points"], [[0, 0, 0], [30, 0, 0], [-30, 0, 0],
                                           [0, 32, 0], [0, -32, 0], [0, 0, 30], [0, 0, -30]])
        self.assertEqual(info["z_mm"], .5)
        self.assertEqual(audit["axes"], "LPS")
        self.assertEqual(audit["order"], "xyz-z-fastest")
        self.assertEqual(audit["unit"], "HU*" if virtual else "HU")
        self.assertEqual(audit["same_series"], not virtual)
        self.assertEqual(audit["reference_mask_checked"], virtual)
        self.assertEqual(audit["reference_first"], [4, 3, 4] if virtual else [0, 0, 0])
        self.assertEqual(audit["ref_shape"], [61, 45, 39])
        self.assertEqual(audit["model_shape"], [53, 39, 31] if virtual else [61, 45, 39])
        self.assertEqual(audit["sampled_grid_checks"], 4096)
        self.assertEqual(audit["contiguous_slices"], 9)
        self.assertEqual(audit["original_gtv_voxels"], 17*11*9)
        self.assertAlmostEqual(audit["gtv_ml"], 807.84)
        self.assertEqual(audit["overlay_ml"], 807.84)
        self.assertEqual(audit["material_at_centers"], [3]*7)
        self.assertEqual(audit["ct_cells"], (300//pitch)**3)
        self.assertEqual(len(audit["material_counts"]), 5)
        self.assertGreater(min(audit["material_counts"]), 0)
        # Probes at known off-axis plateaux distinguish flips, transposition,
        # lost padding and using the wrong series or the wrong HU conversion.
        probes = [
            ((0, 0, 0), 64, 3),
            ((0, -96, 0), -90, 1),
            ((-90, 16, -10), -660, 2),
            ((96, -8, 0), 860 if virtual else 920, 4),
            ((-18, 96, 0), 450, 4),
            ((18, -24, 90), 660, 4),
            ((138, 138, 138), -980, 0),
            ((-140, -140, 0), -1024, 0),
        ]
        for point, value, medium in probes:
            with self.subTest(point=point):
                self.assertEqual(sample(output / "scan.i16", offset(point), "<h"), value)
                self.assertEqual(sample(output / "ct-material.u8", offset(point, pitch), "B"), medium)
        # 17*6 by 11*8 by 9*10 mm cuboid. Check both signs and all corners.
        bits = output / "gtv.bits"
        for xyz in itertools.product((-51, 50), (-44, 43), (-45, 44)):
            self.assertEqual(mask_bit(bits, xyz), 1)
        for axis, limit in enumerate((51, 44, 45)):
            for v in (-limit-1, limit):
                trial = [0, 0, 0]
                trial[axis] = v
                self.assertEqual(mask_bit(bits, trial), 0)
        with Image.open(output / "preview.png") as preview:
            self.assertEqual(preview.size, (900, 900))
            self.assertEqual(preview.getpixel((738, 426)), (255, 255, 255))
            self.assertEqual(preview.getpixel((180, 498)), (0, 0, 0))
            colors = {rgb for _,rgb in preview.getcolors(maxcolors=900*900)}
            self.assertIn((66, 237, 211), colors)
            self.assertIn((255, 163, 41), colors)
        config = settings.validated(settings.example(cases, key), cases)
        self.assertEqual(config["points"], info["points"])
        self.assertEqual(settings.photons_per_packet(config["points"]), 9744)
        self.assertEqual(len(settings.neighbors(config["points"])), 6)
        altered = copy.deepcopy(config)
        altered["points"][0][0] = .01
        with self.assertRaisesRegex(ValueError, "病例与晶格坐标不一致"):
            settings.validated(altered, cases)
        with self.assertRaisesRegex(ValueError, "不能覆盖"):
            anatomy.extract(self.reference, self.reference, self.points, output)
        with (output / "ct-material.u8").open("r+b") as stream:
            byte = stream.read(1)[0]
            stream.seek(0)
            stream.write(bytes([byte ^ 1]))
        with self.assertRaisesRegex(ValueError, "已发生变化"):
            anatomy.verify(output)

    def test_reference_volume(self):
        self.positive(False, 3, "ctdemo")

    def test_virtual_subset_volume(self):
        self.positive(True, 6, "ctvncdemo")

    def test_incorrect_landmarks(self):
        source = self.points.read_text(encoding="utf8")
        for before, after, reason in [
            ("= LPS", "= RAS", "明确标注 LPS"),
            ("p2,67.5,", "p2,41.5,", "间距不足"),
            ("p2,67.5,", "p2,nan,", "有效球心"),
            ("p2,67.5,", "p2,127.5,", "不在原始肿瘤"),
        ]:
            with self.subTest(reason=reason):
                self.assertIn(before, source)
                bad = self.work / "invalid.fcsv"
                bad.write_text(source.replace(before, after), encoding="utf8")
                self.reject(reason, points=bad)

    def test_bad_frame(self):
        def edit(_, ds):
            ds.FrameOfReferenceUID = demo.uid("bad-frame")
        self.reject("同一坐标系", model=self.clone(self.vnc, edit=edit), virtual=True)

    def test_shifted_subsequence(self):
        def edit(_, ds):
            ds.ImagePositionPatient[0] = float(ds.ImagePositionPatient[0]) + .125
        self.reject("逐点对齐", model=self.clone(self.vnc, edit=edit), virtual=True)

    def test_invalid_slice_sequences(self):
        for pattern, reason in [
            ("image-014.dcm", "漏层"),
            ("image-001.dcm", "无法覆盖"),
        ]:
            with self.subTest(omitted=pattern):
                partial = self.clone(self.vnc, skip=lambda name: name==pattern)
                self.reject(reason, model=partial, virtual=True)

        def duplicate_position(name, ds):
            if name == "image-012.dcm":
                ds.ImagePositionPatient[2] = float(ds.ImagePositionPatient[2]) + 10
        self.reject("重复、漏层", model=self.clone(self.vnc, edit=duplicate_position), virtual=True)

        def duplicate_id(name, ds):
            if name == "image-012.dcm":
                ds.SOPInstanceUID = demo.uid("vnc-0")
        self.reject("重复或空切片", model=self.clone(self.vnc, edit=duplicate_id), virtual=True)

        def mixed(name, ds):
            if name == "image-012.dcm":
                ds.SeriesInstanceUID = demo.uid("other-series")
        self.reject("混有不同序列", model=self.clone(self.vnc, edit=mixed), virtual=True)

        def tilted(name, ds):
            if name == "image-012.dcm":
                ds.ImageOrientationPatient = [1, 0, 0, 0, 0, 1]
        self.reject("无倾斜", model=self.clone(self.vnc, edit=tilted), virtual=True)

    def test_wrong_structure_reference(self):
        def adjust(name, ds):
            if name == "structure.dcm":
                ds.ROIContourSequence[0].ContourSequence[0].ContourData[2] += 10
        self.reject("与对应切片不符", reference=self.clone(self.reference, edit=adjust))

        def missing(name, ds):
            if name == "structure.dcm":
                image = ds.ROIContourSequence[0].ContourSequence[0].ContourImageSequence[0]
                image.ReferencedSOPInstanceUID = demo.uid("missing")
        self.reject("原图缺失", reference=self.clone(self.reference, edit=missing))

        def outside(name, ds):
            if name == "structure.dcm":
                ds.ROIContourSequence[0].ContourSequence[0].ContourData[0] = demo.CENTER[0] - 180
        self.reject("原扫描边界", reference=self.clone(self.reference, edit=outside))

    def test_wrong_mask(self):
        with np.load(self.inputs / "target.npz", allow_pickle=False) as archive:
            fields = {k: archive[k] for k in archive}
        altered = self.work / "changed.npz"
        fields["gtv"][0, 0, 0] = True
        np.savez_compressed(altered, **fields)
        self.reject("历史掩膜不一致", mask=altered)
        fields["gtv"][0, 0, 0] = False
        fields["x_mm"] += .25
        np.savez_compressed(altered, **fields)
        self.reject("未能对齐", mask=altered)

    def test_virtual_description_with_hu_requires_opt_in(self):
        # A vendor may use HU and spell out the series type in its description.
        for separator in (" ", "_", "-", ""):
            with self.subTest(separator=separator):
                def spell_out(_, ds):
                    ds.SeriesDescription = "SYNTHETIC VIRTUAL" + separator + "NONCONTRAST"
                    ds.ImageType = ["DERIVED", "PRIMARY", "AXIAL"]
                    ds.RescaleType = "HU"
                variant = self.clone(self.vnc, edit=spell_out)
                self.reject("虚拟平扫请单独选择", model=variant)
                decoded = anatomy.Scan(variant).intensities(virtual=True)
                self.assertEqual(decoded.shape, (31, 39, 53))
                self.assertEqual(float(decoded.max()), 860)

    def test_missing_unit_requires_unambiguous_original_ct(self):
        ds = anatomy.Scan(self.reference).items[0]
        del ds.RescaleType
        ds.ImageType = ["ORIGINAL", "PRIMARY", "AXIAL"]
        # Do not infer units by looking for a familiar slope or intercept.
        ds.RescaleSlope, ds.RescaleIntercept = 2, -950
        self.assertEqual(anatomy.ct_rescale(ds, virtual=False), (2, -950))
        for tag, value in (
                ("ImageType", ["DERIVED", "PRIMARY", "AXIAL"]),
                ("ImageType", ["ORIGINAL", "PRIMARY", "LOCALIZER"]),
                ("ImageType", ["ORIGINAL", "PRIMARY"]),
                ("ImageType", ["ORIGINAL", "PRIMARY", "AXIAL", "MAT_SPECIFIC"]),
                ("ImageType", None), ("MultienergyCTAcquisition", "YES"),
                ("MultienergyCTAcquisition", ""), ("SeriesDescription", "IODINE"),
                ("SeriesDescription", "VIRTUAL NONCONTRAST"), ("RescaleType", "MG/ML"),
                ("RescaleType", "US"), ("RescaleType", ""), ("RescaleType", "HU*"),
                ("RescaleSlope", 0), ("RescaleIntercept", None)):
            with self.subTest(tag=tag, value=value):
                variant = copy.deepcopy(ds)
                if value is None:
                    delattr(variant, tag)
                else:
                    setattr(variant, tag, value)
                with self.assertRaises(ValueError):
                    anatomy.ct_rescale(variant, virtual=False)
        ds.SeriesDescription = "VNC"
        self.assertEqual(anatomy.ct_value_info(ds).unit, "")
        with self.assertRaisesRegex(ValueError, "虚拟平扫序列类型"):
            anatomy.ct_rescale(ds, virtual=True)

    def test_wrong_intensity_tags(self):
        self.reject("常规 CT 值单位", model=self.vnc)
        self.reject("虚拟平扫序列类型", model=self.reference, virtual=True)

        def tagged(name, ds):
            if name == "image-031.dcm":
                ds.SeriesDescription = "TEST IODINE"
                ds.RescaleType = "MG/ML"
        self.reject("碘浓度", model=self.clone(self.vnc, edit=tagged), virtual=True)

        def bad_scale(name, ds):
            if name == "image-031.dcm":
                ds.RescaleSlope = 0
        self.reject("换算失败", model=self.clone(self.vnc, edit=bad_scale), virtual=True)


if __name__ == "__main__":
    unittest.main(verbosity=2)
