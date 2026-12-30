"""Synthetic fixtures only. Never call a compiler, simulator or installed library."""
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

LINUX = sys.platform.startswith("linux")
if LINUX:
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import navigation as q


def put(folder, name, value):
    path = folder / name
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value), encoding="utf-8")
    return sha256(path.read_bytes()).hexdigest()


def native_result(shape, spacing):
    return dict(shape=list(shape), spacing_mm=list(spacing), tagged_sha256=q.tr.CT_NATIVE_SHA[shape],
                result=dict(centres=math.prod(shape), columns=3, face_ties=6, oblique=8,
                            max_edge_error_cm=0., max_safety_error_cm=0.,
                            max_step_error_cm=0., max_oblique_extra_error_cm=0.))


def result(n):
    rays = {key: dict(tested=count, passed=count, wrong_interior_medium=0)
            for key, count in (("ordinary_and_near_edges", 136), ("exact_edge_corner_ties", 32))}
    trial = dict(n=n, enabled=True, navigation=rays,
                 shell=dict(fake=dict(zero=0, max_above_g4_mm=0, max_below_g4_mm=0)))
    return dict(n=n, trial=trial, tagged_sha256=q.FIXTURES[n], full_probe=f"Verified {n**3} centers, fake")


@unittest.skipUnless(os.name == "nt", "Windows 入口单独验证")
class WindowsLaunchTest(unittest.TestCase):
    def test_both_source_drives_always_use_selected_c_runtime(self):
        source = Path(__file__).with_name("navigation.py").read_bytes()
        for drive in ("C", "D"):
            name = drive + r":\合成 软件\support\navigation.py"
            with self.subTest(drive=drive), patch.object(Path, "resolve", lambda p: p), \
                 patch.dict(os.environ, LATTICE_RUNTIME=r"C:\合成测试\LatticeGPURuntime"), \
                 patch.object(subprocess, "run") as launch, \
                 patch.object(sys, "argv", [name, "verify"]):
                launch.return_value.returncode = 0
                with self.assertRaises(SystemExit) as status:
                    exec(compile(source, name, "exec"), {"__name__": "__main__", "__file__": name})
                self.assertEqual(status.exception.code, 0)
                args, = launch.call_args.args
                self.assertEqual(args[args.index("--cd") + 1], f"/mnt/{drive.lower()}/合成 软件")
                self.assertEqual(args[-4:], ["LATTICE_RUNTIME=/mnt/c/合成测试/LatticeGPURuntime",
                                            "bash", "support/navigation.sh", "verify"])


@unittest.skipUnless(LINUX, "请在 G4-Ubuntu 中运行导航支持测试。")
class NavigationTest(unittest.TestCase):
    def intercept(self, mock):
        value = mock.start()
        self.addCleanup(mock.stop)
        return value

    def setUp(self):
        temporary = TemporaryDirectory(dir=Path(__file__).resolve().parent, prefix=".synthetic-nav-")
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.work = self.root / "ct-nav-build/v2"
        self.dest = self.root / q.NAME
        self.intercept(patch.object(q.subprocess, "Popen", side_effect=AssertionError("禁用外部命令")))
        self.intercept(patch.object(q, "print", create=True))
        self.intercept(patch.object(q.tr, "progress"))
        self.links = self.intercept(patch.object(q.nav, "check_links"))
        # Reuse Studio's real receipt reader but substitute only synthetic
        # values for source header hashes, libraries, object list and release.
        release = {name: put(self.work, "lib/" + name, name) for name in q.nav.ORDER}
        objects = {f"unit-{i}": "0" * 64 for i in range(140)}
        headers = {name: put(self.work, "include/" + name, name) for name in q.tr.CT_HEADERS}
        self.intercept(patch.object(q.tr, "CT_HEADERS", headers))
        digest = sha256("\n".join(sorted(objects)).encode()).hexdigest()
        self.intercept(patch.object(q, "OBJECT_LIST", digest))
        scripts = {name: q.sha(q.nav.HERE / name)
                   for name in ("build.py", "overlay.py", "StudioCtNav.i.hh")}
        plan = dict(workspace=str(self.work), abi=q.nav.ABI, release=release, overlay=headers,
                    objects=sorted(objects), sources=q.nav.SOURCE_DIGEST, scripts=scripts,
                    compilers=[str(q.nav.CXX), str(q.check.CUDA)],
                    marker_object=q.nav.PINNED[q.nav.OLD / q.nav.PROCESS],
                    v1_object=q.nav.PINNED[q.nav.V1 / "UniverseInserter.cc.o"])
        fp = dict(abi=q.nav.ABI, label="studio-ct-exact", plan=put(self.work, "plan.json", plan),
                  headers=headers["orange/OrangeTrackView.hh"], libraries=release, substitutions=objects,
                  loss_spline_process=plan["marker_object"], v1_mapping=plan["v1_object"])
        self.receipt = dict(manifest=put(self.work, "lib/fingerprint.json", fp),
                            geometry=[result(50), result(100)],
                            native=[native_result(*args) for args in q.check.NATIVE_FIXTURES])
        put(self.work, "verified.json", self.receipt)
        (self.work / ".studio-nav").touch()
        self.backend = be = q.tr.Backend.__new__(q.tr.Backend)
        be.root, be.interrupted, be.verified, be.nav = None, False, {}, self.dest
        be.fresh = None
        be.lab = be.g4 = be.cel = self.root / "original"
        be.doctor = lambda **_: be.check_navigation(release)
        self.intercept(patch.object(q.tr, "Backend", return_value=be))

    def test_copy_exact_subset_with_receipt_last(self):
        expected = q.verify(self.work, compact=False)
        def before_receipt(lib, env):
            self.assertEqual(lib, self.dest / "lib")
            self.assertTrue(all((self.dest / name).is_file() for name in q.FILES[:-1]))
            self.assertFalse((self.dest / "verified.json").exists())
        self.links.side_effect = before_receipt
        q.publish(self.work, self.dest, expected)
        self.links.side_effect = None
        self.assertEqual(expected, q.verify(self.dest, compact=True))
        self.assertFalse((self.dest / ".studio-nav").exists())
        with self.assertRaises(q.tr.Problem):
            q.publish(self.work, self.dest, expected)
        self.assertEqual(expected, q.inventory(self.dest, compact=True))

    def test_wrong_rays_and_replaced_receipt(self):
        wrong = self.receipt["geometry"][1]["trial"]["navigation"]["exact_edge_corner_ties"]
        for bad in ("rays", "manifest"):
            with self.subTest(bad=bad):
                wrong["passed"] = 31 if bad == "rays" else 32
                if bad == "manifest":
                    self.receipt["manifest"] = "0" * 64
                put(self.work, "verified.json", self.receipt)
                with self.assertRaises(q.tr.Problem):
                    q.verify(self.work, compact=False)
        self.links.assert_not_called()

    def test_changed_native_receipt(self):
        for field in ("hash", "oblique", "shape", "missing"):
            with self.subTest(field=field):
                item = json.loads(json.dumps(self.receipt))
                second = item["native"][1]
                if field == "hash":
                    second["tagged_sha256"] = "0" * 64
                elif field == "oblique":
                    second["result"]["oblique"] = 7
                elif field == "shape":
                    second["shape"].reverse()
                else:
                    del item["native"]
                put(self.work, "verified.json", item)
                with self.assertRaises(q.tr.Problem):
                    q.verify(self.work, compact=False)
        self.links.assert_not_called()

    def test_changed_after_inspection(self):
        snapshot = q.verify(self.work, compact=False)
        put(self.work, q.LIBRARIES[1], "changed")
        with self.assertRaisesRegex(q.tr.Problem, "变动"):
            q.publish(self.work, self.dest, snapshot)
        self.assertFalse((self.dest / "verified.json").exists())

    def test_link_check_failure(self):
        snapshot = q.verify(self.work, compact=False)
        self.links.side_effect = ValueError("synthetic link failure")
        with self.assertRaises(ValueError):
            q.publish(self.work, self.dest, snapshot)
        self.assertFalse((self.dest / "verified.json").exists())

    def test_extra_library(self):
        put(self.work, "lib/extra.so", "unknown")
        with self.assertRaises(q.tr.Problem):
            q.verify(self.work, compact=False)

    def test_dependency_check(self):
        units = {"fake": (q.nav.SRC / "earlier/sample.cc", {})}
        obj = put(self.work, "objects/earlier/sample.cc.o", "sample")
        put(self.work, "plan.json", dict(workspace=str(self.work), objects=["fake"]))
        put(self.work, "lib/fingerprint.json", dict(substitutions={"fake": obj}))
        deps = [str(self.work / name) for name in q.HEADERS]
        for wrong in (False, True):
            if wrong:
                deps.append(str(q.nav.SRC / "orange/OrangeTrackView.hh"))
            dep = put(self.work, "objects/earlier/sample.cc.d", deps)
            put(self.work, "objects/earlier/sample.cc.json",
                dict(node="fake", dependency=dep, object=obj))
            if not wrong:
                q.evidence(self.work, units)
            else:
                with self.assertRaisesRegex(q.tr.Problem, "头文件"):
                    q.evidence(self.work, units)

    @unittest.skipUnless(str(Path(__file__).resolve()).startswith("/mnt/c/"), "需要 WSL C 盘")
    def test_build_sequence(self):
        other = self.work.parent / "second"
        invoked = []
        def fake_workspace(work, release, units):
            (work / ".studio-nav").touch()
            return {}
        self.intercept(patch.object(q.nav, "workspace", fake_workspace))
        for module, functions in (
            (q.nav, ("reproduce", "compile_units", "recipes", "publish", "verify")),
            (q, ("verify", "evidence")),
        ):
            for name in functions:
                label = module.__name__ + "." + name
                self.intercept(patch.object(module, name, side_effect=lambda *_, key=label, **kw:
                                            invoked.append(key)))
        q.build_fresh(other, {}, {}, {}, 2)
        self.assertEqual(invoked, [
            "rect.nav.build.reproduce", "rect.nav.build.compile_units",
            "rect.nav.build.recipes", "rect.nav.build.publish", "rect.nav.build.verify",
            "navigation.verify", "navigation.evidence"])
        with self.assertRaises(q.tr.Problem):
            q.build_fresh(other, {}, {}, {}, 2)
        self.assertFalse(self.dest.exists())

    def test_no_writes_on_existing_target_and_bad_paths(self):
        self.intercept(patch.object(q, "ROOT", Path("/mnt/d/studio")))
        self.intercept(patch.dict(os.environ, LATTICE_RUNTIME=str(self.root)))
        self.dest.mkdir()
        for action in ("build", "install"):
            with patch.object(sys, "argv", ["navigation.py", action]):
                with self.assertRaisesRegex(q.tr.Problem, "已存在"):
                    q.main()
        self.assertEqual(list(self.dest.iterdir()), [])
        for invalid in ("/mnt/d/studio", "relative", str(self.dest / "nested")):
            with patch.dict(os.environ, LATTICE_RUNTIME=invalid):
                self.backend.nav = Path(invalid) / q.NAME
                with self.assertRaises(q.tr.Problem):
                    q.paths(self.backend, "v2")

    @unittest.skipUnless(str(Path(__file__).resolve()).startswith("/mnt/c/"), "需要 WSL C 盘")
    def test_workspace_and_scratch_scope(self):
        old = (q.nav.TMP, q.check.TMP, q.overlay.TMP)
        with q.scratch_at(self.work.parent), q.locked(self.work):
            self.assertEqual(q.nav.output_path(self.work), self.work)
            self.assertEqual(q.check.TMP, self.work.parent)
            self.assertEqual(q.overlay.TMP, self.work.parent)
        self.assertEqual((q.nav.TMP, q.check.TMP, q.overlay.TMP), old)


if __name__ == "__main__":
    unittest.main()
