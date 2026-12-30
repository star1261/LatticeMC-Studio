"""Independent large-block receipt checks, with no simulation or external files."""
from contextlib import ExitStack
import hashlib
import os
from pathlib import Path
import sys
import tempfile
import threading
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import records


class Reader:
    """A private file with controllable read and close behavior."""
    def __init__(self, stream, read, close_error=False):
        self.stream, self.read, self.close_error = stream, read, close_error

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.stream.close()
        if self.close_error:
            raise OSError("close failed")

    def fileno(self):
        return self.stream.fileno()

    def readinto(self, buf):
        return self.read(self.stream, buf)


class ReceiptTests(unittest.TestCase):
    def setUp(self):
        stack = ExitStack()
        self.addCleanup(stack.close)
        self.root = Path(stack.enter_context(tempfile.TemporaryDirectory()))
        self.arm = self.root / "gpu"
        self.arm.mkdir()
        self.path = self.arm / "blocks.f64"
        self.data = bytes(range(251)) * 201
        self.path.write_bytes(self.data)
        self.expected = hashlib.sha256(self.data).hexdigest()
        self.cpus = stack.enter_context(patch.object(os, "process_cpu_count", return_value=4, create=True))
        stack.enter_context(patch.object(records, "_RECEIPT_PARALLEL_BYTES", 4096))
        stack.enter_context(patch.object(records, "_RECEIPT_BUFFER_BYTES", 8192))

    def tearDown(self):
        self.assertFalse(any(t.name.startswith("receipt-sha") for t in threading.enumerate()))

    def digest(self):
        return records._receipt_blocks_sha(self.path)

    def use_reader(self, read, close_error=False):
        stream = self.path.open("rb", buffering=0)
        self.addCleanup(stream.close)
        return patch.object(Path, "open", return_value=Reader(stream, read, close_error))

    def test_byte_order_and_tails(self):
        for n in (0, 1, 4095, 4096, 8191, 8192, 8193, 16384, len(self.data)):
            with self.subTest(n=n):
                self.path.write_bytes(self.data[:n])
                self.assertEqual(self.digest(), hashlib.sha256(self.data[:n]).hexdigest())

    def test_low_resources_or_unavailable_thread_use_serial_hash(self):
        with patch.object(records, "ThreadPoolExecutor", side_effect=AssertionError("unexpected thread")):
            for count in (None, 1, 2):
                self.cpus.return_value = count
                self.assertEqual(self.digest(), self.expected)
            self.cpus.return_value = 4
            self.path.write_bytes(b"abc")
            self.assertEqual(self.digest(), hashlib.sha256(b"abc").hexdigest())
        self.path.write_bytes(self.data)
        with patch.object(records, "sha", wraps=records.sha) as serial:
            with patch.object(records, "bytearray", side_effect=MemoryError, create=True):
                self.assertEqual(self.digest(), self.expected)
            with patch.object(records, "ThreadPoolExecutor", side_effect=OSError):
                self.assertEqual(self.digest(), self.expected)
            with patch.object(threading.Thread, "start", side_effect=RuntimeError("thread limit")):
                self.assertEqual(self.digest(), self.expected)
            with patch.object(threading.Thread, "start", side_effect=KeyboardInterrupt), \
                    self.assertRaises(KeyboardInterrupt):
                self.digest()
            self.assertEqual(serial.call_count, 3)

    def test_short_reads_and_background_overlap(self):
        second_read = threading.Event()
        actual = hashlib.sha256()
        calls = 0

        def read(src, buf):
            nonlocal calls
            calls += 1
            if calls == 2:
                second_read.set()
            return src.readinto(memoryview(buf)[:3013])

        class Hash:
            def update(inner, data):
                self.assertTrue(data.readonly)
                self.assertTrue(second_read.wait(timeout=2))
                actual.update(data)

            def hexdigest(inner):
                return actual.hexdigest()

        with self.use_reader(read), patch.object(records.hashlib, "sha256", return_value=Hash()):
            self.assertEqual(self.digest(), self.expected)

    def test_file_io_and_length_errors_are_not_retried(self):
        def failed(src, buf):
            raise OSError("read failed")

        def growth(src, buf):
            return src.readinto(buf) or 1

        with patch.object(records, "sha", side_effect=AssertionError("unexpected retry")):
            for read in (failed, growth, lambda src, buf: 0, lambda src, buf: None):
                with self.use_reader(read), self.assertRaises((ValueError, OSError)):
                    self.digest()
            with self.use_reader(lambda src, buf: src.readinto(buf), close_error=True), self.assertRaises(OSError):
                self.digest()

    def test_changed_input_and_worker_error_abort(self):
        def read(src, buf):
            n = src.readinto(buf)
            if not n:
                stat = self.path.stat()
                os.utime(self.path, ns=(stat.st_atime_ns, stat.st_mtime_ns - 5000000000))
            return n

        with self.use_reader(read), self.assertRaises(ValueError):
            self.digest()
        with patch.object(os.path, "samestat", return_value=False), self.assertRaises(ValueError):
            self.digest()

        class Failed:
            def update(self, data):
                if len(data) < 8192:
                    raise RuntimeError("last hash update failed")

        with patch.object(records.hashlib, "sha256", return_value=Failed()), \
                patch.object(records, "sha", side_effect=AssertionError("unexpected retry")), \
                self.assertRaisesRegex(RuntimeError, "last hash"):
            self.digest()

    def test_receipt_is_independent_of_ledger_and_signals(self):
        for name in ("request.json", "positions.csv", "measurement.json", "report.html",
                     "dose-grid-mass.f64", "gpu.f32", "gpu/proofs.zip", "gpu/ledger.json",
                     "gpu/energy.f64", "gpu/signals.f64"):
            (self.root / name).write_bytes(name.encode("ascii"))
        cfg = dict(engine="gpu", save_grid=True, scoring=dict(storage="full"))
        values = dict(dose_sha256=records.sha(self.root / "gpu.f32"),
                      energy_sha256=records.sha(self.arm / "energy.f64"))
        checked = dict(config=cfg, devices={"gpu": values})
        with patch.object(records, "_receipt_blocks_sha", records.sha):
            old = records.digest_record(self.root, checked)
        self.assertEqual(records.digest_record(self.root, checked), old)
        self.assertEqual(old["files"]["gpu/blocks.f64"], self.expected)
        for name in ("gpu/blocks.f64", "gpu/signals.f64"):
            path = self.root / name
            clean = path.read_bytes()
            path.write_bytes(clean[:-1] + bytes([clean[-1] ^ 1]))
            self.assertNotEqual(records.digest_record(self.root, checked), old)
            path.write_bytes(clean)
        cfg.pop("scoring")
        with patch.object(records, "_receipt_blocks_sha", side_effect=AssertionError("wrong archive")):
            self.assertEqual(records.digest_record(self.root, checked)["files"]["gpu/blocks.f64"], self.expected)


if __name__ == "__main__":
    unittest.main()
