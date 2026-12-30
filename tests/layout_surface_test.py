"""3-D preview geometry stays in CT physical coordinates and never mutates masks."""
import unittest
import numpy as np
import layout_surface as surface


class SurfaceTest(unittest.TestCase):
    def test_uniform_elongated_object(self):
        shape, step = (19, 11, 9), [1., 2., 3.]
        orig = np.array([101., -4., 76.])
        axes = [origin+np.arange(n)*d for n, d, origin in zip(shape, step, orig)]
        mask = np.ones(shape, bool)
        saved = mask.copy()
        pts, normals, faces = surface.preview(mask, axes, step, budget=8000)
        self.assertEqual(len(faces), 2*(19*11+19*9+11*9))
        self.assertEqual(len(pts), len(faces)+2)
        np.testing.assert_allclose(pts.min(axis=0), orig-.5*np.asarray(step))
        np.testing.assert_allclose(pts.max(axis=0), orig+(np.asarray(shape)-.5)*step)
        np.testing.assert_allclose(np.linalg.norm(normals, axis=1), 1)
        center = orig+(np.asarray(shape)-1)*np.asarray(step)*.5
        self.assertGreater(np.min(((pts-center)*normals).sum(axis=1)), 0)
        self.assertGreaterEqual(faces.min(), 0)
        self.assertLess(faces.max(), len(pts))
        np.testing.assert_array_equal(mask, saved)

    def test_one_cell_thickness_and_budget(self):
        shape = (1, 55, 44)
        axes = [np.arange(n) for n in shape]
        p, _, f = surface.preview(np.ones(shape, bool), axes, [.1, 1, 1], budget=1000)
        self.assertLessEqual(len(f), 1000)
        np.testing.assert_allclose(p.min(axis=0), [-.05, -.5, -.5])
        np.testing.assert_allclose(p.max(axis=0), [.05, 54.5, 43.5])
        self.assertIsNone(surface.preview(np.zeros(shape, bool), axes, [.1, 1, 1], budget=500))

    def test_nonuniform_coordinates_and_mask_islands(self):
        axes = [np.array([0, .1, .5, .6, 1.1, 1.5]), np.arange(8), np.arange(11)*3.]
        mask = np.zeros((6, 8, 11), bool)
        mask[2:5, 1:7, 2:9] = True
        mask[0, 0, 0] = True
        mask.flags.writeable = False
        pts, normals, faces = surface.preview(mask, axes, [.1, 1, 3], budget=10000)
        self.assertEqual(len(faces), surface.crossings(mask))
        self.assertAlmostEqual(pts[:, 0].max(), 1.3)
        self.assertTrue(np.isfinite(normals).all())
        self.assertTrue(np.isfinite(pts).all())
