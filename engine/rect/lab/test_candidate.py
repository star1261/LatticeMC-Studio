"""Pure Python tests. No disk images or private input files."""
import json
import unittest

from rect import rect_input
from rect.lab import candidate


class CandidateTest(unittest.TestCase):
    def test_only_shell_changes(self):
        n = 50
        labels = bytes(range(5)) * (n**3 // 5)
        original = rect_input.geometry_bytes(labels, n)
        trial = candidate.geometry_bytes(labels, n)
        self.assertEqual(trial, candidate.implicit_air(original))
        self.assertEqual(original, rect_input.geometry_bytes(labels, n))
        old_world = rect_input._json(rect_input._world())
        before, tail = original.split(old_world)
        self.assertTrue(trial.startswith(before))
        self.assertTrue(trial.endswith(tail))
        world = json.loads(trial[len(before):-len(tail)])
        self.assertEqual(world["volumes"][-1], {"faces": [], "zorder": "B"})
        world["volumes"][-1] = json.loads(old_world)["volumes"][-1]
        self.assertEqual(world, json.loads(old_world))
        with self.assertRaises(ValueError):
            candidate.implicit_air(trial)

    def test_refuse_other_inputs(self):
        with self.assertRaises(ValueError):
            candidate.geometry_bytes(bytes(10), 50)
        with self.assertRaises(ValueError):
            candidate.geometry_bytes(b"\x05" * 50**3, 50)
        with self.assertRaises(ValueError):
            candidate.implicit_air(b'{"universes":[]}')
        with self.assertRaises(TypeError):
            candidate.implicit_air("not geometry bytes")


if __name__ == "__main__":
    unittest.main()
