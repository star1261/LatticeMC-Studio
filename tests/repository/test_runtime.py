"""Contract checks for the packaged runtime. No live WSL install or GPU needed."""
import importlib.util
import io
import json
import os
from pathlib import Path, PureWindowsPath
import subprocess
import sys
import tarfile
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from tools import desktop, workspace


def check(ok, message):
    if not ok:
        raise ValueError(message)


def load_runtime():
    spec = importlib.util.spec_from_file_location("compute_access_test_target",
                                                   ROOT / "backend/runtime/compute_access.py")
    module = importlib.util.module_from_spec(spec)
    with patch.dict(sys.modules, settings=SimpleNamespace(check=check)):
        spec.loader.exec_module(module)
    return module


class Discovery(unittest.TestCase):
    def setUp(self):
        self.rt = load_runtime()
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        folder = Path(temp.name)
        exe = folder / "System32/wsl.exe"
        exe.parent.mkdir()
        exe.touch()
        (folder / "Engine").mkdir()
        (folder / "Engine/engine.tar.gz").touch()
        self.rt.HOME = folder / "Studio"
        isolated = patch.dict(os.environ, {"SystemRoot": str(folder)}, clear=True)
        isolated.start()
        self.addCleanup(isolated.stop)

    def test_automatic_selection_skips_incompatible_distributions(self):
        answer = SimpleNamespace(returncode=0, stdout="Ubuntu\nUbuntu-24.04\nG4-Ubuntu\n".encode("utf-16-le"))
        with patch.object(self.rt.subprocess, "run", return_value=answer), \
             patch.object(self.rt, "_compatible", side_effect=[False, True]) as probe:
            self.assertEqual(self.rt.distribution()[1], "Ubuntu")
            self.assertEqual([c.args[1] for c in probe.call_args_list], ["Ubuntu-24.04", "Ubuntu"])
            self.rt.command(self.rt.HOME, str)
            self.assertEqual(probe.call_count, 2)
            probe.side_effect = [True]
            self.assertIn("Ubuntu-24.04", self.rt.command(None, str))

    def test_explicit_selection_never_switches(self):
        os.environ["LATTICEMC_WSL"] = "ubuntu"
        answer = SimpleNamespace(returncode=0, stdout=b"Ubuntu-24.04\nUbuntu\n")
        with patch.object(self.rt.subprocess, "run", return_value=answer), \
             patch.object(self.rt, "_compatible", side_effect=AssertionError("unexpected fallback")):
            self.assertEqual(self.rt.distribution()[1], "Ubuntu")
            self.rt.distribution.cache_clear()
            os.environ["LATTICEMC_WSL"] = "Missing"
            with self.assertRaisesRegex(ValueError, "没有找到指定"):
                self.rt.distribution()

    def test_no_compatible_candidate_and_viewer(self):
        answer = SimpleNamespace(returncode=0, stdout=b"Ubuntu\nG4-Ubuntu\n")
        with patch.object(self.rt.subprocess, "run", return_value=answer) as run, \
             patch.object(self.rt, "_compatible", return_value=False):
            with self.assertRaisesRegex(ValueError, "没有找到可用"):
                self.rt.distribution()
            os.environ["LATTICEMC_VIEWER"] = "1"
            with self.assertRaisesRegex(ValueError, "浏览模式"):
                self.rt.distribution()
            self.assertEqual(run.call_count, 1)

    def test_platform_probe_only_accepts_ready_marker(self):
        self.rt.HOME = SimpleNamespace(resolve=lambda: PureWindowsPath("D:/Test build/Studio"))
        good = SimpleNamespace(returncode=0, stdout=b"LATTICEMC_PLATFORM_READY\n")
        bad = SimpleNamespace(returncode=0, stdout=b"other\n")
        with patch.object(self.rt.subprocess, "run", side_effect=[
                subprocess.TimeoutExpired("wsl", 1), bad, good]) as run:
            self.assertEqual([self.rt._compatible(ROOT/"wsl.exe", "Ubuntu") for _ in range(3)],
                             [False, False, True])
            cmd = run.call_args.args[0]
            self.assertIn("/mnt/d/Test build/Studio", cmd)
            self.assertEqual(cmd[-1], "--platform-check")
            self.assertNotIn("--doctor", cmd)

    def test_device_identity_is_internal_and_revalidated(self):
        os.environ["LATTICEMC_GPU_INDEX"] = "2"
        gpu_id = "GPU-11223344-5566-7788-9900-112233445566"
        caps = dict(cpu=True, gpu=True, summary="ready", device_id=gpu_id,
                    device=dict(name="test", index=2, sms=36))
        dev = self.rt.availability(["CAPS " + json.dumps(caps)])
        self.assertNotIn("device_id", dev)
        self.assertEqual(os.environ["LATTICEMC_GPU_UUID"], gpu_id)
        with patch.object(self.rt, "distribution", return_value=("wsl.exe", "Ubuntu")):
            self.assertIn("LATTICEMC_GPU_UUID="+gpu_id, self.rt.command(self.rt.HOME, str))
        for field, value in (("index",0), ("index",True), ("sms",0), ("sms",True),
                             ("name",""), ("name","Bad\nname")):
            with self.subTest(field=field, value=value):
                invalid = dict(caps, device={**caps["device"], field: value})
                with self.assertRaises(ValueError):
                    self.rt.availability(["CAPS " + json.dumps(invalid)])
                self.assertNotIn("LATTICEMC_GPU_UUID", os.environ)
        self.rt.availability(["CAPS " + json.dumps(caps)])
        self.rt.availability(['CAPS {"cpu":true,"gpu":false,"summary":"cpu"}'])
        self.assertNotIn("LATTICEMC_GPU_UUID", os.environ)


class Bundle(unittest.TestCase):
    def test_release_notices_and_guides(self):
        version = workspace.WINDOWS["version"]
        for name in ("NOTICE.md", "ThirdParty-README.txt"):
            text = workspace.release_notice(name)
            self.assertIn(version, text)
            self.assertNotIn("@RELEASE@", text)
            self.assertIn("Members of the Geant4 Collaboration", text)
        for name in ("desktop", "installer"):
            text = (ROOT / name / "guide.html").read_text("utf8")
            self.assertIn(version.replace("-rc", " RC"), text)
            self.assertIn("工作台资料目录", text)

    def test_packaging_sees_paths_in_binaries_and_fails_on_wrong_file(self):
        for file, blob in [("lib.so", b"ELF\0/mnt/x/src/example"),
                           ("exe", b"ELF\0/home/local/sample"), ("data.json", b"/tmp/user")]:
            with self.subTest(file=file), self.assertRaises(workspace.BuildError):
                workspace.check_native_paths(file, blob)
        with TemporaryDirectory() as folder:
            path = Path(folder) / "engine.tar.gz"
            data = b"ELF\0/build/latticemc/src/example"
            member = tarfile.TarInfo("engine/test")
            member.size = len(data)
            with tarfile.open(path,"w:gz") as tar:
                tar.addfile(member,io.BytesIO(data))
            catalog = {"engine":{"root":"engine"}, "files":{"test":workspace.digest(data)}}
            desktop.check_engine(path,catalog)
            catalog["files"]["test"] = "bad"
            with self.assertRaisesRegex(workspace.BuildError,"changed"):
                desktop.check_engine(path,catalog)
