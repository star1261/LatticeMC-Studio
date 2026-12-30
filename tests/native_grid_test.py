"""Native CT grid contract and importer tests.

The 61 x 45 x 39 fixture with 6/8/10 mm spacing is deliberately non-cubic and
anisotropic.  No patient data, GPU or WSL is used here.
"""
from __future__ import annotations

import copy
import csv
import shutil

import pydicom
import json
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
STUDIO = HERE.parent
if str(STUDIO) not in sys.path:
    sys.path.insert(0, str(STUDIO))
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import geometry as geo
import synthetic_ct as demo
from synthetic_ct import anatomy, settings

CENTER = (37.5, -52.25, 68.75)
RELATIVE = [[0, 0, 0], [30, 0, 0], [-30, 0, 0], [0, 32, 0],
            [0, -32, 0], [0, 0, 30], [0, 0, -30]]


class GeometryContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        first = [CENTER[a] + (-180, -176, -190)[a] for a in range(3)]
        cls.geo = geo.make_native((61, 45, 39), (6, 8, 10), first,
                                  source_shape=(61, 45, 39))
        cls.points = np.asarray(RELATIVE, dtype="f8")

    def test_derived_fields(self):
        g = self.geo
        self.assertEqual(g["shape"], [61, 45, 39])
        self.assertEqual(g["spacing_mm"], [6.0, 8.0, 10.0])
        self.assertAlmostEqual(g["voxel_volume_mm3"], 480.0)
        np.testing.assert_allclose(g["center_mm"], CENTER)
        np.testing.assert_allclose(g["first_center_rel_mm"], [-180, -176, -190])
        np.testing.assert_allclose(g["bounds_rel_mm"], [[-183, 183], [-180, 180], [-195, 195]])
        np.testing.assert_allclose(g["world_half_mm"], [333, 330, 345])
        np.testing.assert_allclose(g["source_square_half_mm"], [258, 270])
        self.assertEqual(geo.count(g), 107055)
        self.assertEqual(geo.mask_bytes(g), (107055 + 7) // 8)
        self.assertEqual(geo.sha256(g), geo.sha256(json.loads(json.dumps(g))))
        self.assertNotIn("grid_mm", g)

    def test_index_roundtrip(self):
        g = self.geo
        idx = geo.index_of(g, self.points)
        self.assertEqual(idx[0].tolist(), [30, 22, 19])
        self.assertEqual(idx.tolist(), [[30, 22, 19], [35, 22, 19], [25, 22, 19],
                                        [30, 26, 19], [30, 18, 19], [30, 22, 22], [30, 22, 16]])
        np.testing.assert_allclose(geo.center_of(g, idx), self.points)
        rng = np.random.default_rng(7)
        for _ in range(200):
            i = [int(rng.integers(0, n)) for n in g["shape"]]
            c = geo.center_of(g, i)
            self.assertEqual(geo.index_of(g, c).tolist(), i)

    def test_geometry_integrity(self):
        g = geo.make_native([7, 5, 4], [.1, .2, .5], [10, 20, 30])
        for key, field, value in (("crop", "offset", [0, 0, 1]),
                                  ("crop", "source_shape", [7, 6, 4]),
                                  ("direction", "tilted", True),
                                  ("direction", "dicom_iop", [0] * 6),
                                  ("dose", "voxel_volume_mm3", 1),
                                  ("dose", "first_center_mm", [0] * 3),
                                  ("dose", "first_center_rel_mm", [0] * 3),
                                  ("material", "first_center_rel_mm", [0] * 3)):
            with self.subTest(key=key, field=field), self.assertRaises(ValueError):
                changed = copy.deepcopy(g)
                changed[key][field] = value
                geo.validate(changed)
        swapped = geo.make_legacy(3)
        swapped["kind"] = geo.KIND_NATIVE
        with self.assertRaises(ValueError):
            geo.validate(swapped)
        self.assertEqual(geo.validate(g)["spacing_mm"], [.1, .2, .5])

    def test_ball_sampling(self):
        g = self.geo
        expected = {0: [1, 10, 6]}
        for kind, a, b, mutual, center, lo, hi in geo.samples(self.points):
            ix, iy, iz = geo.ball_indices(g, center, lo, hi)
            if a == 0 and b is None:
                self.assertEqual(len(ix), expected[0][kind], (kind, a))
            if kind == 3 and a == 0:
                self.assertGreaterEqual(len(ix), 1)
        # An isotropic 1 mm legacy grid keeps the old core sampling count.
        legacy = geo.make_legacy(1, [300, 300, 300])
        ix, iy, iz = geo.ball_indices(legacy, [0, 0, 0], 0, 5)
        self.assertEqual(len(ix), 552)
        self.assertEqual(geo.index_of(legacy, [0, 0, 0]).tolist(), [150, 150, 150])
        np.testing.assert_allclose(geo.center_of(legacy, [150, 150, 150]), [0.5, 0.5, 0.5])

    def test_empty_sphere_rejected(self):
        # z=15 lies between the 10 mm slice centres and the nearest voxel centre
        # is sqrt(3^2+4^2+5^2) mm away, so the 5 mm core sphere has no voxel.
        with self.assertRaisesRegex(ValueError, "取样球没有可用体素"):
            geo.validate_points(self.geo, [[15, 20, 15], [-30, 0, 0]])

    def test_slices_and_bits(self):
        g = self.geo
        self.assertEqual(geo.slice_dims(g, "xy"), (61, 45))
        self.assertEqual(geo.slice_dims(g, "xz"), (61, 39))
        self.assertEqual(geo.slice_dims(g, "yz"), (45, 39))
        arr = np.arange(geo.count(g), dtype="i4").reshape(61, 45, 39)
        xy = geo.slice_values(arr, g, "xy", 19)
        self.assertEqual(xy.shape, (45, 61))
        self.assertEqual(int(xy[0, 0]), int(arr[0, 0, 19]))
        self.assertEqual(geo.bit_index(g, (1, 2, 3)), 1 * 45 * 39 + 2 * 39 + 3)

    def test_legacy_geometry(self):
        g = geo.legacy_from_case(dict(points=RELATIVE, grid_mm=3, ct=[512, 512, 121]))
        self.assertEqual(g["kind"], geo.KIND_LEGACY)
        self.assertEqual(g["shape"], [300, 300, 300])
        self.assertEqual(g["material"]["shape"], [100, 100, 100])
        self.assertEqual(g["material"]["repeat"], [3, 3, 3])
        self.assertEqual(g["voxel_volume_mm3"], 1.0)
        self.assertEqual(g["source_shape"], [512, 512, 121])


class SyntheticNativeImport(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.holder = tempfile.TemporaryDirectory(prefix="studio-native-grid-")
        cls.addClassCleanup(cls.holder.cleanup)
        cls.root = Path(cls.holder.name) / "fixture"
        demo.create(cls.root)
        cls.cases = cls.root / "cases"
        cls.out = cls.cases / "ctnative"
        cls.audit = anatomy.extract(cls.root / "reference", cls.root / "reference",
                                    cls.root / "lattice.fcsv", cls.out)
        cls.case = json.loads((cls.out / "case.json").read_bytes())

    def test_native_case_fields(self):
        a, c = self.audit, self.case
        self.assertEqual(c["schema"], 2)
        self.assertEqual(a["schema"], 2)
        self.assertEqual(a["geometry"], c["geometry"])
        self.assertEqual(a["geometry_sha256"], geo.sha256(a["geometry"]))
        self.assertEqual(a["ct_cells"], 107055)
        self.assertEqual(a["material_counts"], [84618, 18764, 265, 3135, 273])
        self.assertEqual(a["material_at_centers"], [3] * 7)
        self.assertEqual(a["overlay_voxels"], 1683)
        self.assertAlmostEqual(a["overlay_ml"], 807.84)
        self.assertAlmostEqual(a["gtv_ml"], 807.84)
        self.assertEqual(a["model_shape"], [61, 45, 39])
        self.assertEqual(c["ct"], [61, 45, 39])
        self.assertEqual(c["points"], RELATIVE)
        self.assertEqual(a["geometry"]["kind"], "ct-native")
        self.assertEqual(a["geometry"]["shape"], [61, 45, 39])
        self.assertEqual(a["geometry"]["spacing_mm"], [6.0, 8, 10])
        np.testing.assert_allclose(a["geometry"]["center_mm"], CENTER)
        self.assertEqual(a["geometry"]["bounds_rel_mm"], [[-183, 183], [-180, 180], [-195, 195]])
        self.assertEqual(c["z_mm"], 0.0)
        self.assertEqual(c["z_index"], 19)
        self.assertEqual(c["preview"]["height"], 885)
        self.assertEqual(c["preview"]["width"], 900)
        self.assertAlmostEqual(c["preview"]["bounds_rel_mm"][0][1], 183.0)
        self.assertEqual((self.out / "ct-material.u8").stat().st_size, 107055)
        self.assertEqual((self.out / "scan.i16").stat().st_size, 107055 * 2)
        self.assertEqual((self.out / "gtv.bits").stat().st_size, 13382)
        self.assertEqual(set(c["hashes"]),
                         {"ct-material.u8", "scan.i16", "gtv.bits", "preview.png", "audit.json"})
        self.assertEqual(anatomy.verify(self.out), c)
        config = settings.validated(settings.example(self.cases, "ctnative"), self.cases)
        self.assertEqual(config["points"], RELATIVE)

    def test_native_probes_and_mask(self):
        from PIL import Image
        labels = np.fromfile(self.out / "ct-material.u8", dtype="u1").reshape(61, 45, 39)
        hu = np.fromfile(self.out / "scan.i16", dtype="<i2").reshape(61, 45, 39)
        g = self.case["geometry"]
        probes = [((0, 0, 0), 64, 3), ((0, -96, 0), -90, 1), ((-90, 16, -10), -660, 2),
                  ((96, -8, 0), 920, 4), ((-18, 96, 0), 450, 4), ((18, -24, 90), 660, 4),
                  ((138, 138, 138), -980, 0), ((-140, -140, 0), -1024, 0)]
        for point, value, medium in probes:
            with self.subTest(point=point):
                i, j, k = geo.index_of(g, point)
                self.assertEqual(int(hu[i, j, k]), value)
                self.assertEqual(int(labels[i, j, k]), medium)
        bits = np.fromfile(self.out / "gtv.bits", dtype="u1")
        mask = np.unpackbits(bits, bitorder="little")[:107055].astype(bool).reshape(61, 45, 39)
        self.assertEqual(int(mask.sum()), 1683)
        # The GTV box is x 22..38, y 17..27, z 15..23 in native voxel indices.
        self.assertTrue(mask[22:39, 17:28, 15:24].all())
        self.assertFalse(mask[21, 17:28, 15:24].any())
        self.assertFalse(mask[22:39, 16, 15:24].any())
        self.assertFalse(mask[22:39, 17:28, 14].any())
        with Image.open(self.out / "preview.png") as image:
            self.assertEqual(image.size, (900, 885))

    def test_native_empty_sphere_rejected(self):
        bad = self.root / "empty.fcsv"
        with bad.open("x", encoding="utf-8", newline="") as out:
            out.write("# CoordinateSystem = LPS\n")
            out.write("# columns = id,x,y,z,ow,ox,oy,oz,vis,sel,lock,label,desc,associatedNodeID\n")
            writer = csv.writer(out, lineterminator="\n")
            for i, rel in enumerate(((15, 20, 15), (-30, 0, 0)), 1):
                writer.writerow([f"p{i}", *[CENTER[a] + rel[a] for a in range(3)],
                                 1, 0, 0, 0, 1, 1, 0, f"T{i}", "", ""])
        target = self.cases / "ctempty"
        with self.assertRaisesRegex(ValueError, "取样球没有可用体素"):
            anatomy.extract(self.root / "reference", self.root / "reference", bad, target)
        self.assertFalse(target.exists())

    def test_decimal_pixel_and_slice_spacing(self):
        folder = self.root / "micro"
        folder.mkdir()
        planes = anatomy.Scan(self.root / "reference").planes
        for i, (_, path) in enumerate(planes[:5]):
            item = pydicom.dcmread(path)
            item.PixelSpacing = ["0.125", "0.1"]
            item.ImagePositionPatient = ["50.0", "-75.0", f"{800+i*.1:.1f}"]
            item.save_as(folder / path.name)
        scan = anatomy.Scan(folder)
        self.assertEqual(scan.step, (.1, .125, .1))
        self.assertEqual(scan.shape[2], 5)

    def test_cumulative_slice_drift(self):
        # Individual increments stay within tolerance, while slice 38 drifts by 0.285 mm.
        drift = self.root / "drift"
        shutil.copytree(self.root / "reference", drift)
        for i, (_, path) in enumerate(anatomy.Scan(drift).planes):
            if i > 23:
                item = pydicom.dcmread(path)
                z = float(item.ImagePositionPatient[2])
                item.ImagePositionPatient[2] = round(z + (i - 23) * .019, 5)
                item.save_as(path)
        target = self.cases / "ctdrift"
        with self.assertRaisesRegex(ValueError, "累计偏差"):
            anatomy.extract(drift, drift, self.root / "lattice.fcsv", target)
        self.assertFalse(target.exists())

    def test_legacy_1mm_option(self):
        target = self.cases / "ctlegacy1"
        audit = anatomy.extract(self.root / "reference", self.root / "reference",
                                self.root / "lattice.fcsv", target, pitch=1)
        case = json.loads((target / "case.json").read_bytes())
        g = case["geometry"]
        self.assertEqual(case["schema"], 2)
        self.assertEqual(g["kind"], "legacy-cube-300")
        np.testing.assert_allclose(geo.rel_to_lps(g, case["points"]),
                                   anatomy.read_points(self.root / "lattice.fcsv"), rtol=0, atol=1e-6)
        self.assertEqual(g["shape"], [300, 300, 300])
        self.assertEqual(g["spacing_mm"], [1.0, 1.0, 1.0])
        self.assertEqual(g["material"]["shape"], [300, 300, 300])
        self.assertEqual(g["material"]["repeat"], [1, 1, 1])
        self.assertEqual(g["voxel_volume_mm3"], 1.0)
        self.assertEqual(g["source_shape"], [61, 45, 39])
        self.assertEqual(audit["ct_cells"], 27_000_000)
        self.assertEqual(audit["overlay_voxels"], 807_840)
        self.assertAlmostEqual(audit["overlay_ml"], 807.84)
        self.assertEqual(case["z_mm"], 0.5)
        self.assertEqual(case["z_index"], 150)
        self.assertEqual((target / "ct-material.u8").stat().st_size, 27_000_000)
        self.assertEqual((target / "scan.i16").stat().st_size, 54_000_000)
        self.assertEqual((target / "gtv.bits").stat().st_size, 3_375_000)
        self.assertEqual(anatomy.verify(target), case)

    def test_vnc_native_crop(self):
        target = self.cases / "ctvncnative"
        audit = anatomy.extract(self.root / "vnc", self.root / "reference",
                                self.root / "lattice.fcsv", target, virtual=True,
                                mask=self.root / "target.npz")
        case = json.loads((target / "case.json").read_bytes())
        g = case["geometry"]
        self.assertEqual(g["shape"], [53, 39, 31])
        self.assertEqual(g["spacing_mm"], [6.0, 8, 10])
        self.assertEqual(g["source_shape"], [61, 45, 39])
        self.assertEqual(g["crop"]["offset"], [4, 3, 4])
        np.testing.assert_allclose(g["center_mm"], CENTER)
        self.assertEqual(case["ct"], [53, 39, 31])
        self.assertEqual(case["points"], RELATIVE)
        self.assertEqual(audit["material_at_centers"], [3] * 7)
        self.assertEqual(audit["material_counts"], [41640, 18764, 265, 3135, 273])
        self.assertEqual(audit["overlay_voxels"], 1683)
        self.assertAlmostEqual(audit["overlay_ml"], 807.84)
        self.assertAlmostEqual(audit["gtv_ml"], 807.84)
        self.assertEqual(audit["reference_first"], [4, 3, 4])
        self.assertTrue(audit["same_series"] is False)
        self.assertEqual(case["z_index"], 15)
        self.assertEqual(case["z_mm"], 0.0)
        self.assertEqual(anatomy.verify(target), case)

    def test_legacy_schema1_still_works(self):
        target = self.cases / "ctold"
        anatomy.extract(self.root / "reference", self.root / "reference",
                        self.root / "lattice.fcsv", target, pitch=3)
        case = json.loads((target / "case.json").read_bytes())
        self.assertEqual(case["schema"], 1)
        self.assertEqual(case["grid_mm"], 3)
        self.assertEqual(anatomy.verify(target), case)
        derived = geo.legacy_from_case(case)
        self.assertEqual(derived["shape"], [300, 300, 300])
        self.assertEqual(derived["material"]["repeat"], [3, 3, 3])


if __name__ == "__main__":
    unittest.main(verbosity=2)
