"""No installed libraries or patient data needed for the writer tests."""
import json
import unittest

from rect import rect_input
from rect.nav.overlay import MARKER, geometry_bytes


class CtNavigationWriterTest(unittest.TestCase):
    def test_only_marker_changes(self):
        labels = bytes(range(5)) * (50**3 // 5)
        before = rect_input.geometry_bytes(labels, 50)
        trial = geometry_bytes(labels, 50)
        world = rect_input._json(rect_input._world())
        prefix, tail = before.split(world)
        self.assertTrue(trial.startswith(prefix))
        self.assertTrue(trial.endswith(tail))
        tagged = json.loads(trial[len(prefix):-len(tail)])
        self.assertEqual(tagged["volumes"][0]["flags"], 1 | MARKER)
        self.assertEqual(MARKER & 15, 0)
        tagged["volumes"][0]["flags"] &= ~MARKER
        self.assertEqual(tagged, json.loads(world))
        self.assertEqual(before, rect_input.geometry_bytes(labels, 50))

    def test_original_input_validation(self):
        with self.assertRaises(ValueError):
            geometry_bytes(bytes(60**3), 60)
        with self.assertRaises(ValueError):
            geometry_bytes(bytes([5]) * 50**3, 50)


if __name__ == "__main__":
    unittest.main()
