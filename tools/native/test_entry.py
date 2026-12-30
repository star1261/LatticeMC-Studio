"""Offline checks for the native launch contract. No compiler or driver needed."""
from __future__ import annotations

import os
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import patch

from tools import native
from tools.workspace import BuildError


class EntryTests(unittest.TestCase):
    def test_local_paths(self):
        self.assertEqual(native._linux_path(r"Q:\有空 格\job one"), "/mnt/q/有空 格/job one")
        self.assertEqual(native._linux_path("/mnt/d/work"), "/mnt/d/work")
        for invalid in ("", "relative", "D:current", r"\\server\share\folder", "D:/a\nb"):
            with self.subTest(path=invalid), self.assertRaises(BuildError):
                native._linux_path(invalid)

    def test_incomplete_stage(self):
        with tempfile.TemporaryDirectory() as folder, self.assertRaises(BuildError):
            native.run(Path(folder), ["--doctor"])

    def test_passthrough(self):
        with tempfile.TemporaryDirectory() as folder:
            src = Path(folder).resolve()
            (src / "run.sh").touch()
            (src / "transport.py").touch()
            runtime = native._linux_path(str(src)) if os.name == "nt" else str(src)
            job = Path("病例 & 1 ($value)") / "run_1"
            expected = native._linux_path(str(job.absolute())) if os.name == "nt" else str(job.absolute())
            for args in (["--doctor"], ["--build"], ["--session-fast-grouped", str(job)]):
                original = list(args)
                with self.subTest(args=args), patch.dict(os.environ, {"LATTICE_RUNTIME": str(src), "LATTICE_WSL": ""}), \
                        patch.object(subprocess, "run", return_value=subprocess.CompletedProcess([], 7)) as child:
                    self.assertEqual(native.run(src, args), 7)
                    self.assertEqual(args, original)
                    child.assert_called_once()
                    command, = child.call_args.args
                    kwargs = child.call_args.kwargs
                    suffix = ["bash", "run.sh", args[0]] + ([expected] if len(args) == 2 else [])
                    self.assertEqual(command[-len(suffix):], suffix)
                    self.assertEqual(kwargs["cwd"], src)
                    self.assertEqual(set(kwargs), {"cwd", "env"})
                    if os.name == "nt":
                        self.assertEqual(command[1:5], ["-d", "G4-Ubuntu", "-u", "root"])
                        self.assertIn("LATTICE_RUNTIME=" + runtime, command)
                    else:
                        self.assertEqual(kwargs["env"]["LATTICE_RUNTIME"], runtime)
