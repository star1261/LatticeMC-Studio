"""Source builds never depend on the developer's installed runtime or GPU."""
from __future__ import annotations

from argparse import Namespace
import hashlib
import importlib.util
import io
import os
import posixpath
import re
from pathlib import Path
import subprocess
import tarfile
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from tools import native, source_build, workspace as ws


def load(path):
    spec = importlib.util.spec_from_file_location(path.stem, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


boot = load(ws.ROOT / "tools/native/bootstrap.py")
receipt = load(ws.ROOT / "backend/compute/source_receipt.py")


class SourceBuild(unittest.TestCase):
    def setUp(self):
        # Keep simulated compiler and GPU inventory out of real build logs.
        trace = patch("builtins.print")
        trace.start()
        self.addCleanup(trace.stop)

    def test_source_launch_keeps_desktop_requests_and_receipts(self):
        import studio
        with TemporaryDirectory() as tmp:
            out = Path(tmp)
            (out / "verify").mkdir()
            auto = ["desktop", "--source-if-unbuilt"]
            self.assertTrue(studio.source_launch(studio.options(auto), out))
            self.assertFalse(studio.source_launch(studio.options(["desktop"]), out))
            for opt in (["--gpu", "0"], ["--wsl", "Linux"], ["--data", "."], ["--viewer"]):
                self.assertFalse(studio.source_launch(studio.options(auto + opt), out))
            for name in ("preview.json", "release.json", "desktop.json"):
                receipt = out / "verify" / name
                receipt.write_bytes(b"invalid")
                self.assertFalse(studio.source_launch(studio.options(auto), out))
                receipt.unlink()

    def test_default_out_with_empty_setting(self):
        with patch.dict(os.environ, {"LATTICEMC_OUT": ""}):
            self.assertEqual(ws.defaults(), ws.ROOT / "out")

    def test_private_runtime_selection(self):
        with TemporaryDirectory() as tmp, patch.dict(os.environ, {"LATTICE_WSL": "", "LATTICE_RUNTIME": ""}):
            out = Path(tmp).resolve()
            ws.record(out / "verify/source-runtime.json", {"wsl": "CheckBox", "prefix": "/opt/test-a"})
            source_build.select(out)
            self.assertEqual(native.distribution(), "CheckBox")
            self.assertEqual(os.environ["LATTICE_RUNTIME"], "/opt/test-a/runtime")
            os.environ.update(LATTICE_RUNTIME="different", LATTICE_WSL="")
            source_build.select(out)
            self.assertEqual(os.environ["LATTICE_WSL"], "")
            self.assertEqual(os.environ["LATTICE_RUNTIME"], "different")

    def test_invalid_paths_and_names(self):
        for name in ("-e", "../project", "a b", "wsl\n", "wsl;", "bad/work"):
            with self.subTest(name=name), self.assertRaises(ws.BuildError):
                native.distribution(name)
        for path in ("/", "/mnt/c/project", "/opt", "home/project", "/opt/../bin", "/dev/tty",
                     "/etc/example", "/opt/link name", "/opt//try", "/opt/./build"):
            with self.subTest(path=path), self.assertRaises(ws.BuildError):
                source_build.prefix_path(path)
        self.assertEqual(source_build.prefix_path("/opt/project-1.2"), "/opt/project-1.2")

    def test_unrelated_directory_is_untouched(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            (root / "user-file").write_bytes(b"keep")
            with patch.object(boot.os, "getuid", return_value=root.stat().st_uid, create=True), self.assertRaises(ValueError):
                boot.prepare(root)
            self.assertEqual([p.name for p in root.iterdir()], ["user-file"])
            self.assertEqual((root / "user-file").read_bytes(), b"keep")

    def test_architecture_uses_cuda_device_zero(self):
        class Cuda:
            def cudaGetDeviceCount(self, count):
                count._obj.value = 2
                return 0

            def cudaDeviceGetAttribute(self, target, attribute, device):
                target._obj.value = {75: 8, 76: 6}[attribute]
                return device

        with patch.object(boot.ctypes, "CDLL", return_value=Cuda()), \
             patch.object(subprocess, "check_output", return_value="sm_75\nsm_86\nsm_120\n") as query:
            self.assertEqual(boot.architecture(), "86")
            query.return_value = "sm_120\n"
            with self.assertRaises(ValueError):
                boot.architecture()

    def test_pinned_downloads_only(self):
        lock = ws.read_json(ws.ROOT / "tools/native/upstream.json")
        self.assertEqual(len(lock), 15)
        self.assertEqual(len([entry for entry in lock.values() if entry.get("directory", "").startswith("data/")]), 12)
        for entry in lock.values():
            self.assertRegex(entry["sha256"], r"^[0-9a-f]{64}$")
            self.assertRegex(entry["url"], r"^https://(gitlab\.cern\.ch|geant4-data\.web\.cern\.ch|"
                             r"developer\.download\.nvidia\.com|codeload\.github\.com)/")

    def test_offline_and_corrupt_cache(self):
        with TemporaryDirectory() as temp, patch.object(boot, "run") as external:
            root = Path(temp)
            for part in ("input", "tmp", "downloads"):
                (root / part).mkdir()
            cfg = Namespace(archives=root / "input", offline=True)
            spec = {"sha256": hashlib.sha256(b"public").hexdigest()}
            for data in (None, b"changed"):
                if data:
                    (root / "input/x").write_bytes(data)
                with self.assertRaises(ValueError):
                    boot.download(root, "x", spec, cfg)
                self.assertFalse((root / "downloads/x").exists())
            (root / "input/x").write_bytes(b"public")
            output = boot.download(root, "x", spec, cfg)
            self.assertEqual(output.read_bytes(), b"public")
            output.write_bytes(b"broken")
            with self.assertRaises(ValueError):
                boot.download(root, "x", spec, cfg)
            external.assert_not_called()

    def test_extract_only_expected_directory(self):
        with TemporaryDirectory() as temp:
            root = Path(temp).resolve()
            for part in ("tmp", "source", "logs"):
                (root / part).mkdir()
            file = root / "sample.tar.gz"
            with tarfile.open(file, "w:gz") as tar:
                info = tarfile.TarInfo("upstream/test")
                info.size = 2
                tar.addfile(info, io.BytesIO(b"ok"))
            spec = {"directory": "source/wrong", "sha256": ws.sha(file)}
            with self.assertRaises(ValueError):
                boot.unpack(root, file, spec)
            spec["directory"] = "source/upstream"
            boot.unpack(root, file, spec)
            boot.unpack(root, file, spec)
            self.assertEqual((root / "source/upstream/test").read_bytes(), b"ok")

    def test_two_distinct_navigation_patches(self):
        patches = ws.read_json(ws.PACK / "engine.lock.json")["patches"]
        self.assertEqual(patches["ct-nav-v2"], receipt.PATCHED)
        self.assertEqual(patches["ct-nav-v3"], receipt.DENSITY_PATCHED)
        digest = "0" * 64
        scripts = {k: digest for k in receipt.SCRIPTS | receipt.DENSITY_SCRIPTS}
        plan = dict(format="studio-ct-source-1", source_hash=receipt.SOURCE, objects=10,
                    cuda_objects=4, scripts=scripts, source_changes=receipt.DENSITY_PATCHED, arch="86")
        fp, ready = {"label": "studio-ct-source"}, {"scripts": scripts, "arch": "86"}
        receipt.inspect_plan(plan, fp, ready, ws.require, indexed=True)
        with self.assertRaises(ws.BuildError):
            receipt.inspect_plan(plan, fp, ready, ws.require, indexed=False)
        with self.assertRaises(ws.BuildError):
            receipt.inspect_plan(plan, fp, dict(ready, arch="120"), ws.require, indexed=True)

    def test_generated_help_links_resolve(self):
        files = ws.inventory()
        reverse = {src: dest for dest, src in files.items()}
        for dest, src in files.items():
            if not dest.endswith(".md"):
                continue
            doc = ws.markdown_links((ws.ROOT / src).read_bytes(), src, dest, reverse).decode("utf8")
            for link in re.findall(r"\]\(([^)\s]+)\)", doc):
                path = link.partition("#")[0]
                if not path or ":" in path or path.startswith("/"):
                    continue
                target = posixpath.normpath(posixpath.join(posixpath.dirname(dest), path))
                with self.subTest(page=dest, link=link):
                    self.assertTrue(target in files or any(p.startswith(target + "/") for p in files))

    def test_all_native_ct_inputs_kept_byte_exact(self):
        mapping = ws.inventory()
        manifest = ws.read_json(ws.ROOT / "engine/src/ct_input/version.json")
        for path, digest in manifest["sources"].items():
            with self.subTest(path=path):
                self.assertEqual(ws.sha(ws.ROOT / mapping[path]), digest)
