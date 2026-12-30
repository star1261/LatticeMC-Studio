"""GPU status is optional. No driver, CT or transport process is needed here."""
from http.client import HTTPConnection
import json
import os
from pathlib import Path
import subprocess
import sys
import threading
from types import SimpleNamespace
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import server
from ui import device_stats as stats

SAMPLE = dict(index=0, name="NVIDIA Example", utilization_pct=98, used_mib=1200, total_mib=8192)
ROW = "0, NVIDIA Example, 98, 1200, 8192\r\n"


class DeviceStats(unittest.TestCase):
    def test_strict_board_values(self):
        self.assertEqual(stats._parse(ROW), SAMPLE)
        self.assertEqual(stats._parse('3, "GPU, one", [N/A], 0, 100'),
                         dict(index=3, name="GPU, one", utilization_pct=None, used_mib=0, total_mib=100))
        for text in ("", ROW + ROW, "0, , 0, 10, 100", "0, GPU, 101, 1, 100", "0, GPU, 1, 101, 100",
                     "1, GPU, -1, 3, 100", "0, GPU, 7, 0, 0", "1, GPU, 1, N/A, N/A", "4, GPU, 5%, 1, 2",
                     "-1, GPU, 0, 2, 3", "４, GPU, 0, 2, 3", "100, GPU, 0, 2, 3", "GPU, 2, 3, 4"):
            with self.subTest(text=text):
                self.assertIsNone(stats._parse(text))

    @unittest.skipUnless(os.name == "nt", "Windows NVIDIA tool")
    def test_fixed_program_and_unavailable_driver(self):
        with patch.object(subprocess, "run", return_value=SimpleNamespace(stdout=ROW)) as run:
            self.assertEqual(stats._read_gpu(), SAMPLE)
            args, kwargs = run.call_args
            self.assertEqual(Path(args[0][0]), Path(os.environ["SystemRoot"])/"System32"/"nvidia-smi.exe")
            self.assertEqual(args[0][1:], ["--id=0",
                "--query-gpu=index,name,utilization.gpu,memory.used,memory.total", "--format=csv,noheader,nounits"])
            self.assertFalse(kwargs.get("shell"))
            self.assertEqual(kwargs["creationflags"], subprocess.CREATE_NO_WINDOW)
            self.assertLessEqual(kwargs["timeout"], 2)
            self.assertTrue(kwargs["check"])
            for malformed in ("error", "GPU, 24, 100", "GPU, 24, 100, 200, extra", '"broken'):
                run.return_value = SimpleNamespace(stdout=malformed)
                self.assertIsNone(stats._read_gpu())
            for error in (FileNotFoundError(), PermissionError(), subprocess.TimeoutExpired("test", 2),
                          subprocess.CalledProcessError(1, "test")):
                run.side_effect = error
                self.assertIsNone(stats._read_gpu())

    def test_slow_probe_is_async_and_deduplicated(self):
        sampler = stats.GpuSampler()
        started, release = threading.Event(), threading.Event()
        threads = []

        def probe():
            threads.append(threading.current_thread())
            started.set()
            release.wait(3)
            return SAMPLE

        with patch.object(stats, "_read_gpu", side_effect=probe) as query:
            try:
                self.assertIsNone(sampler.snapshot())
                self.assertTrue(started.wait(2))
                for _ in range(12):
                    self.assertIsNone(sampler.snapshot())
                self.assertEqual(query.call_count, 1)
            finally:
                release.set()
                for worker in threads:
                    worker.join(2)
            value = sampler.snapshot()
            self.assertEqual(value, SAMPLE)
            value["used_mib"] = 0
            self.assertEqual(sampler.snapshot(), SAMPLE)
            self.assertEqual(query.call_count, 1)

    def test_stale_readings_and_failure_backoff(self):
        sampler = stats.GpuSampler()
        with patch.object(stats, "time") as clock, patch.object(stats.threading, "Thread") as thread:
            clock.monotonic.return_value = 10
            with patch.object(stats, "_read_gpu", return_value=SAMPLE):
                sampler._refresh()
            clock.monotonic.return_value = 11
            self.assertEqual(sampler.snapshot(), SAMPLE)
            thread.assert_not_called()
            clock.monotonic.return_value = 18
            self.assertIsNone(sampler.snapshot())
            thread.return_value.start.assert_called_once()
            with patch.object(stats, "_read_gpu", return_value=None):
                sampler._refresh()
            clock.monotonic.return_value = 21
            self.assertIsNone(sampler.snapshot())
            self.assertEqual(thread.call_count, 1)
            clock.monotonic.return_value = 34
            thread.return_value.start.side_effect = RuntimeError("no thread")
            self.assertIsNone(sampler.snapshot())
            self.assertEqual(thread.call_count, 2)

    def test_only_authorized_state_reads_sample_the_board(self):
        snapshot = {"history": [], "running": None}
        app = SimpleNamespace(snapshot=lambda: snapshot, tick=lambda: None)
        with server.LocalServer(app) as http, patch.object(http.gpu, "snapshot", return_value=SAMPLE) as sample:
            loop = threading.Thread(target=http.serve_forever, args=(.05,), daemon=True)
            loop.start()
            try:
                for path, headers, status in (("api/state", {}, 403), ("", {}, 200),
                                               ("api/state", {"X-Lattice":"1"}, 200)):
                    with self.subTest(path=path, headers=headers):
                        conn = HTTPConnection(server.HOST, http.server_port, timeout=3)
                        try:
                            conn.request("GET", http.prefix + path, headers=headers)
                            response = conn.getresponse()
                            body = response.read()
                            self.assertEqual(response.status, status)
                            if path == "api/state" and status == 200:
                                self.assertEqual(json.loads(body), dict(snapshot, gpu=SAMPLE))
                            else:
                                sample.assert_not_called()
                        finally:
                            conn.close()
                sample.assert_called_once()
                self.assertNotIn("gpu", snapshot)
            finally:
                http.shutdown()
                loop.join(2)
