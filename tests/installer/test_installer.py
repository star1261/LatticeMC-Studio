"""Small synthetic installer tests, runnable without the Windows toolchain.

From the repository root: python -B -m unittest discover -s tests/installer
"""
from io import BytesIO
from pathlib import Path
import stat
import tempfile
import unittest
from unittest.mock import patch
from zipfile import ZipFile, ZipInfo

from tools import installer as setup
from tools.workspace import BuildError, digest, record


class InstallerTests(unittest.TestCase):
    @staticmethod
    def item(name):
        return ZipInfo("LatticeMC-Studio/" + name)

    def test_windows_path_rules(self):
        for name in ("", "../lost", "a//b", "a/./b", "C:/x", "a\tb", "a\\b",
                     "NUL.txt", "a/COM0", "lpt²", "ConIn$", "bad.", "a/ x", "b /z",
                     "安装助手.exe", "安装说明.html", "phYsics/a"):
            with self.subTest(name=name), self.assertRaises(BuildError):
                setup._entry(self.item(name), "App")
        with self.assertRaises(BuildError):
            setup._entry(ZipInfo("other/a"), "App")
        with self.assertRaises(BuildError):
            setup._entry(self.item("binary.dll"), "Resources")
        self.assertEqual(setup._entry(self.item("Physics/公开资源"), "Resources"), "Physics/公开资源")

    def test_only_plain_unencrypted_files(self):
        for attrs in (stat.S_IFLNK << 16, stat.FILE_ATTRIBUTE_REPARSE_POINT,
                      stat.FILE_ATTRIBUTE_DIRECTORY):
            item = self.item("a")
            item.external_attr = attrs
            with self.subTest(attrs=attrs), self.assertRaises(BuildError):
                setup._entry(item, "App")
        item = self.item("a")
        item.flag_bits = 1
        with self.assertRaises(BuildError):
            setup._entry(item, "App")

    def catalogue(self, names):
        with tempfile.TemporaryDirectory() as temp:
            archives = {"App": Path(temp) / "app.zip", "Resources": Path(temp) / "physics.zip"}
            for group, entries in (("App", names), ("Resources", ["Physics/data"])):
                with ZipFile(archives[group], "w") as archive:
                    for name in entries:
                        archive.writestr(self.item(name), b"content")
            with patch.dict(setup.COUNTS, {"App": len(names), "Resources": 1}):
                return setup._catalogue(archives)

    def test_catalogue_is_sorted_and_grouped(self):
        parts, data = self.catalogue(["z", "LatticeMC Studio.exe"])
        checksum = digest(b"content")
        self.assertEqual(parts["App"]["files"], 2)
        self.assertEqual(data.decode(), f"App\t{checksum}\t7\tLatticeMC Studio.exe\n"
                                         f"Resources\t{checksum}\t7\tPhysics/data\n"
                                         f"App\t{checksum}\t7\tz\n")

    def test_duplicate_names_and_file_directory_collisions(self):
        for names in (["a", "A"], ["b", "B/c"], ["c/d", "C"]):
            with self.subTest(names=names), self.assertRaises(BuildError):
                self.catalogue(["LatticeMC Studio.exe", *names])
        with self.assertRaises(BuildError):
            self.catalogue(["missing-launcher"])

    def test_segment_boundary(self):
        source, dest = BytesIO(b"appresources"), BytesIO()
        self.assertEqual(setup._transfer(source, 3, writer=dest), digest(b"app"))
        self.assertEqual(source.read(), b"resources")
        self.assertEqual(dest.getvalue(), b"app")
        with self.assertRaises(BuildError):
            setup._transfer(BytesIO(b"incomplete"), 128)

    def test_protect_existing_distribution(self):
        with tempfile.TemporaryDirectory() as temp:
            proof, dist = Path(temp) / "proof", Path(temp) / "dist"
            dist.mkdir()
            target = dist / setup.SETUP
            target.write_bytes(b"fixture")
            with self.assertRaises(BuildError):
                setup._guard_dist(dist, proof)
            info = {"setup": setup.SETUP, "sha256": digest(b"fixture"), "guide_sha256": digest(b"guide")}
            record(proof / "build.json", info)
            setup._guard_dist(dist, proof)
            target.write_bytes(b"changed")
            with self.assertRaises(BuildError):
                setup._guard_dist(dist, proof)
            self.assertEqual(target.read_bytes(), b"changed")
