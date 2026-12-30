"""Exercise the two-stage file workflow with synthetic bytes and no compiler."""
from hashlib import sha256
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

LINUX = sys.platform.startswith("linux")
if LINUX:
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import patches as p
    import prepare as q


def put(path, contents):
    path.parent.mkdir(exist_ok=True, parents=True)
    path.write_bytes(contents)


@unittest.skipUnless(LINUX, "请在 G4-Ubuntu 中运行修正库测试。")
class PreparationTest(unittest.TestCase):
    def setUp(self):
        self.temporary = TemporaryDirectory(dir=q.HERE, prefix=".support-test-")
        self.addCleanup(self.temporary.cleanup)
        tmp = Path(self.temporary.name)
        base = tmp / "installation"
        self.source = tmp / "original"
        for name in (p.IMPORTER, p.MICRO, p.MAT, p.LOSS, p.UNIVERSE,
                     "CMakeLists.txt", "COPYRIGHT", "cmake/example", "external/example"):
            put(self.source / name, b"original")
        self.files = q.source_files(self.source)
        self.updates = {key: key.name.encode() for key in (p.MICRO, p.MAT, p.LOSS, p.UNIVERSE)}
        self.be = SimpleNamespace(
            env={}, arch="120", jobs="2", g4=tmp / "g4", cel=tmp / "cel",
            libs={"cpu": base / "combined", "gpu": base / "loss-spline"})
        self.objects = [f"src/orange/CMakeFiles/synthetic/{i}.cc.o" for i in range(61)]
        self.ct = SimpleNamespace(
            BASE=base, OUT=tmp / "rect", ORIG=base / "build", NAME="liborange.so",
            CXX="/usr/bin/c++", TARGET=self.objects[0],
            old_libraries=lambda: {k: q.sha(self.be.libs["cpu"] / k) for k in q.tr.LIBS})
        self.calls = []
        self.interrupt = False
        imports = {path.name: sha256(self.updates.get(path, b"original")).hexdigest()
                   for path in (p.IMPORTER, p.MICRO, p.MAT)}
        for change in (
            patch.object(q, "print", create=True),
            patch.object(q.tr, "IMPORTS", imports),
            patch.object(q.tr, "LOSS", {str(p.LOSS): sha256(self.updates[p.LOSS]).hexdigest()}),
            patch.object(q.subprocess, "run", self.fake_command),
        ):
            change.start()
            self.addCleanup(change.stop)

    def fake_command(self, cmd, **kwargs):
        self.calls.append(cmd)
        root, tree = self.ct.ORIG, self.ct.BASE / "tree"
        self.assertEqual(cmd[0], "cmake")
        self.assertEqual(kwargs["cwd"], self.ct.BASE)
        if cmd[1] == "-S":
            self.assertIn("-DFETCHCONTENT_FULLY_DISCONNECTED=ON", cmd)
            self.assertIn("-DCELERITAS_BUILTIN_nlohmann_json=OFF", cmd)
            self.assertIn("-DCMAKE_CUDA_ARCHITECTURES=120", cmd)
            options = {a[2:].split(":")[0]: b for a, b in
                       (k.split("=", 1) for k in cmd if str(k).startswith("-D"))}
            options.update(CMAKE_GENERATOR="Ninja", CMAKE_PROJECT_VERSION="0.7.1",
                           CMAKE_HOME_DIRECTORY=tree)
            put(root / "CMakeCache.txt", "".join(
                f"{k}:STRING={v}\n" for k, v in options.items()).encode())
            for key in ("Config.hh", "Version.hh"):
                for folder in (root, self.be.cel):
                    put(folder / "include/corecel" / key, b"synthetic")
            return
        self.assertEqual(cmd[1], "--build")
        current = (tree / p.LOSS).read_bytes()
        if self.interrupt and current == self.updates[p.LOSS]:
            raise RuntimeError("synthetic interruption")
        for name in q.tr.LIBS:
            put(root / "lib" / name, current if name == "libceleritas.so" else b"unchanged")
        for obj in self.objects:
            put(root / obj, b"object")
        rule = "build lib/liborange.so: LINK " + " ".join(self.objects) + " || dependency"
        put(root / "build.ninja", rule.encode())

    def build(self):
        q.physics(self.be, self.ct, self.source, self.files, self.updates, "nvcc", Path("json"))

    def test_second_invocation_and_missing_object(self):
        self.build()
        self.assertEqual(self.files, q.source_files(self.source))
        with self.assertRaises(q.tr.Problem):
            self.build()
        self.assertEqual(len(self.calls), 3)
        # A zero-length object must fail even when all library receipts still match.
        put(self.ct.ORIG / self.objects[-1], b"")
        with self.assertRaisesRegex(q.tr.Problem, "目标文件"):
            q.check_physics_build(self.be, self.ct, self.files, self.updates, "nvcc")

    def test_failed_loss_build(self):
        self.interrupt = True
        with self.assertRaisesRegex(RuntimeError, "synthetic interruption"):
            self.build()
        q.tree_matches(self.ct, self.files, self.updates)
        self.assertFalse(self.be.libs["gpu"].exists())
        self.assertEqual(self.files, q.source_files(self.source))

    def test_unexpected_physics_edit(self):
        put(self.source / p.LOSS, b"unexpected")
        with self.assertRaisesRegex(q.tr.Problem, "编译副本"):
            self.build()
        self.assertEqual(self.calls, [])

    def test_ambiguous_edit(self):
        for code in ("missing", "match-match"):
            with self.assertRaises(ValueError):
                p.replace_once(code, "match", "new")


if __name__ == "__main__":
    unittest.main()
