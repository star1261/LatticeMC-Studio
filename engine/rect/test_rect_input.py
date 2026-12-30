"""Standard library checks for the synthetic ORANGE geometry writer."""
import array
import json
import tempfile
import unittest
from pathlib import Path

if __package__:
    from .rect_input import geometry_bytes, write_geometry
else:
    from rect_input import geometry_bytes, write_geometry


class RectInputTest(unittest.TestCase):
    n = 50
    size = n**3

    def test_geometry(self):
        raw = bytearray(self.size)
        points = [(0, 0, 0), (0, 0, 1), (0, 1, 0), (1, 0, 0), (49, 49, 49)]
        grid = memoryview(raw).cast("B", (self.n,) * 3)
        for code, point in enumerate(points):
            grid[point] = code
        body = geometry_bytes(grid, self.n)
        self.assertEqual(body, geometry_bytes(bytes(raw), self.n))
        payload = json.loads(body)
        self.assertEqual(payload["_units"], "cgs")
        world, rect, *leaves = payload["universes"]
        self.assertEqual(world["bbox"], [[-30] * 3, [30] * 3])
        self.assertEqual(world["volumes"][1]["bbox"], [[-15] * 3, [15] * 3])
        self.assertEqual(world["parent_volumes"], [1])
        self.assertEqual(world["daughters"], [1])
        self.assertEqual(rect["_type"], "rectarray")
        for axis in "xyz":
            self.assertEqual(rect[axis], [(6 * k - 150) / 10 for k in range(51)])
        self.assertEqual(len(rect["translations"]), self.size * 3)
        self.assertFalse(any(rect["translations"]))
        self.assertEqual(len(rect["daughters"]), self.size)
        self.assertEqual([rect["daughters"][i] for i in (0, 1, 50, 2500, self.size - 1)],
                         [2, 3, 4, 5, 6])
        self.assertEqual([u["volume_labels"][1] for u in leaves],
                         ["AirInsert", "Water", "LungInsert", "SoftInsert", "BoneInsert"])

    def test_invalid_grid(self):
        for bad in (bytes(self.size - 1), bytes(self.size + 1),
                    bytes(self.size - 1) + b"\x05", b"\xff" + bytes(self.size - 1),
                    array.array("b", bytes(self.size)), array.array("H", bytes(self.size * 2)),
                    memoryview(bytes(self.size)).cast("B", (self.n, self.n * self.n)),
                    memoryview(bytes(self.size * 2))[::2]):
            with self.assertRaises(ValueError):
                geometry_bytes(bad, self.n)
        for n in (50.0, 25, 100, True, "50"):
            with self.assertRaises(ValueError):
                geometry_bytes(bytes(self.size), n)

    def test_file_is_not_overwritten(self):
        with tempfile.TemporaryDirectory(dir=Path(__file__).resolve().parent) as folder:
            path = Path(folder) / "synthetic.json"
            original = bytes(self.size)
            self.assertEqual(write_geometry(path, original, self.n), path)
            self.assertEqual(write_geometry(path, original, self.n), path)
            with self.assertRaises(FileExistsError):
                write_geometry(path, bytes([4]) * self.size, self.n)
            self.assertEqual(path.read_bytes(), geometry_bytes(original, self.n))
            with self.assertRaises(ValueError):
                write_geometry(path.with_suffix(".gdml"), original, self.n)


if __name__ == "__main__":
    unittest.main()
