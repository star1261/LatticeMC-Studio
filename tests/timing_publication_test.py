"""Byte-for-byte and failure-mode checks for streaming study publication."""
import errno
import hashlib
import io
import threading
from contextlib import ExitStack
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch
import zipfile

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import study_job as job
import study_measure


def digest(data):
    return hashlib.sha256(data).hexdigest()


class PublicationTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name)
        self.parts = []
        self.blocks = np.arange(1, 21, dtype="<f8").reshape(5, 4)
        for i, rows in enumerate((self.blocks[:2], self.blocks[2:])):
            path = self.base / f"part-{i}"
            path.mkdir()
            data = rows.tobytes()
            proof = f"proof for {i}".encode("ascii")
            (path / "gpu.f64").write_bytes(data)
            (path / "gpu.zip").write_bytes(proof)
            segment = dict(inside=rows.sum(axis=1).tolist(), blocks_sha256=digest(data),
                           proof_sha256=digest(proof))
            self.parts.append((path, {"gpu": segment}))
        # Standard mode. The marked region is indexed on the original grid.
        self.ids = np.array([0, 2, 3, 6])
        self.ctx = SimpleNamespace(saved_count=4, saved=self.ids,
            selection=lambda a: a[self.ids], cfg={"points": [[0., 0., 0.]]},
            grams=np.arange(1., 8.),
            regions=[SimpleNamespace(ids=np.array([0, 6]), meta=dict(index=0),
                                    fraction=np.array([.5, 1.]))])

    def assemble(self, name="dest", count=5):
        dest = self.base / name
        dest.mkdir()
        with patch.object(job, "_COPY_BYTES", 7):
            checksum = job._assemble_blocks(dest, self.ctx, self.parts, "gpu", count)
        return dest, checksum

    def replay(self, dest, checksum):
        energies = np.zeros(7)
        energies[self.ids] = self.blocks.sum(axis=0)
        dose = (energies * (study_measure.factor(self.ctx.cfg) / 5) / self.ctx.grams).astype("<f4")
        signals = (.5*self.blocks[:, 0] + self.blocks[:, -1])[:, None]
        entries = [meta["gpu"] for _, meta in self.parts]
        job.replay_blocks(self.ctx, dest, signals, entries, energies, dose, checksum)

    def test_parallel_and_small_archives_match_all_bytes(self):
        with patch.object(job, "_HASH_PARALLEL_BYTES", 0), patch.object(job, "_HASH_TASK_BYTES", 0), \
                patch.object(job.os, "process_cpu_count", return_value=4, create=True):
            dest, checksum = self.assemble()
            self.replay(dest, checksum)
        ref, other = self.assemble("serial")
        self.replay(ref, other)
        self.assertEqual(checksum, digest(self.blocks.tobytes()))
        self.assertEqual(checksum, other)
        self.assertEqual((dest/job.BLOCKS).read_bytes(), self.blocks.tobytes())
        self.assertEqual((dest/job.PROOF).read_bytes(), (ref/job.PROOF).read_bytes())
        with zipfile.ZipFile(dest/job.PROOF) as z:
            self.assertEqual(z.namelist(), ["000000.zip", "000001.zip"])
            self.assertEqual(z.read("000001.zip"), b"proof for 1")

    def test_bad_segment_and_proof_block_assembly(self):
        path = self.parts[-1][0]
        for i, name in enumerate(("gpu.f64", "gpu.zip")):
            data = (path/name).read_bytes()
            (path/name).write_bytes(data[:-1] + bytes([data[-1] ^ 1]))
            with self.assertRaises(ValueError):
                self.assemble(f"bad-{i}")
            (path/name).write_bytes(data)
        with self.assertRaises(ValueError):
            self.assemble("wrong-count", count=6)
        (path/"gpu.f64").write_bytes(b"")
        with self.assertRaises(ValueError):
            self.assemble("truncated")

    def test_empty_chunks_are_still_checked(self):
        self.ctx.saved_count = 0
        for folder, meta in self.parts:
            (folder/"gpu.f64").write_bytes(b"")
            meta["gpu"]["blocks_sha256"] = digest(b"")
        dest, checksum = self.assemble()
        self.assertEqual(checksum, digest(b""))
        self.assertEqual((dest/job.BLOCKS).stat().st_size, 0)
        self.parts[0][1]["gpu"]["blocks_sha256"] = digest(b"invalid")
        with self.assertRaises(ValueError):
            self.assemble("bad")

    def test_resume_rechecks_payloads_and_checkpoint_identity(self):
        # A resumed segment must still be deeply checked without a publisher.
        work = self.base/"checkpoints"/"current"
        work.mkdir(parents=True)
        chunk = self.base/"chunks"/"20261222-121212-abcdef00"
        chunk.mkdir(parents=True)
        job.st.write(chunk/".segment-owner", dict(owner=self.base.name, kind="chunks", id=chunk.name))
        meta = dict(self.parts[0][1]["gpu"], seed=1)
        job.st.write(chunk/"gpu.json", meta)
        job.st.write(chunk/"gpu.zip", b"proof for 0")
        job.st.write(chunk/"gpu.f64", self.blocks[:2].tobytes())
        item = dict(id=chunk.name, digests={"gpu": job.sha(chunk/"gpu.json")})
        status = dict(chunks=[item], segments=1)
        self.ctx.cfg = dict(job.st.BASE, packets=100, seed=1)
        with patch.object(job, "_checkpoint_status", return_value=status):
            self.assertEqual(job.verify_checkpoint(work, self.ctx), status)
            (chunk/"gpu.f64").write_bytes(self.blocks[1:3].tobytes())
            with self.assertRaisesRegex(ValueError, "逐批数据"):
                job.verify_checkpoint(work, self.ctx)
            (chunk/"gpu.json").write_bytes(job.st.canonical(dict(meta, seed=2)))
            with self.assertRaisesRegex(ValueError, "分段能量摘要"):
                list(job._chunk_index(work, status, self.ctx, deep=False))
            original = Path.read_bytes

            def checked_read(path):
                if path.name == "gpu.json":
                    raise AssertionError("corrupt oversized metadata loaded before validation")
                return original(path)
            with patch.object(job, "_COPY_BYTES", 1), patch.object(Path, "read_bytes", checked_read):
                with self.assertRaisesRegex(ValueError, "分段能量摘要"):
                    list(job._chunk_index(work, status, self.ctx, deep=False))

    def test_replay_checks_both_hashes_and_physical_values(self):
        dest, checksum = self.assemble()
        with self.assertRaisesRegex(ValueError, "计分归档摘要"):
            self.replay(dest, digest(b"other"))
        segment = self.parts[0][1]["gpu"]
        before = segment["blocks_sha256"]
        segment["blocks_sha256"] = digest(b"other")
        with self.assertRaisesRegex(ValueError, "逐批保存文件摘要"):
            self.replay(dest, checksum)
        segment["blocks_sha256"] = before
        self.ctx.regions[0].fraction[0] = 0.
        with self.assertRaisesRegex(ValueError, "区域汇总"):
            self.replay(dest, checksum)

    def test_same_row_and_column_totals_do_not_mask_a_changed_segment(self):
        dest, _ = self.assemble()
        modified = self.blocks.copy()
        # Leave sums, final dose, region signals, and the claimed whole-file
        # hash consistent. The separate segment receipt must catch this.
        modified[:2, 1:3] += [[1., -1.], [-1., 1.]]
        np.testing.assert_array_equal(modified.sum(axis=0), self.blocks.sum(axis=0))
        np.testing.assert_array_equal(modified.sum(axis=1), self.blocks.sum(axis=1))
        changed = modified.tobytes()
        (dest/job.BLOCKS).write_bytes(changed)
        with self.assertRaisesRegex(ValueError, "逐批保存文件摘要"):
            self.replay(dest, digest(changed))

    def test_worker_error_cannot_be_swallowed(self):
        class BrokenDigest:
            def update(self, _):
                raise ValueError("worker failure")

        with job.ThreadPoolExecutor(max_workers=2) as workers, patch.object(job, "_HASH_TASK_BYTES", 0):
            pair = job._BlockDigests(workers)
            pair.whole = BrokenDigest()
            pair.update(b"data")
            with self.assertRaisesRegex(ValueError, "worker failure"):
                pair.end_segment(digest(b"data"))

    def test_mixed_inline_and_worker_updates_have_one_byte_order(self):
        seen = []

        class CountingPool(job.ThreadPoolExecutor):
            def submit(self, function, data):
                seen.append(memoryview(data).nbytes)
                return super().submit(function, data)

        expected = hashlib.sha256()
        with CountingPool(max_workers=2) as pool, patch.object(job, "_HASH_TASK_BYTES", 32):
            pair = job._BlockDigests(pool)
            for chunks in ((b"a"*32, b"tail"), (b"prefix", self.blocks[0], b"last")):
                partial = hashlib.sha256()
                for data in chunks:
                    pair.update(data)
                    partial.update(data)
                    expected.update(data)
                pair.end_segment(partial.hexdigest())
            self.assertEqual(pair.whole.hexdigest(), expected.hexdigest())
        self.assertEqual(seen, [32]*4)

    def test_small_files_and_constrained_cpu_keep_serial_mode(self):
        for cpus,size in ((1, 1<<30), (2, 1<<30), (None, 1<<30), (8, (32<<20)-1)):
            with patch.object(job.os, "process_cpu_count", return_value=cpus, create=True), \
                    job._hash_pool(size) as pool:
                self.assertIsNone(pool)

    def finish_fixture(self, root, *, damaged=None):
        """Exercise real copy + ledger creation, without launching a transport."""
        root.mkdir()
        self.ctx.n = 7
        self.ctx.mode = "standard"
        self.ctx.cfg["engine"] = "gpu"
        self.ctx.signature = lambda: "unit-test"
        work = self.base/"work"
        source = work/"gpu"
        source.mkdir(parents=True, exist_ok=True)
        energy = np.zeros(7, dtype="<f8")
        energy[self.ids] = self.blocks.sum(axis=0)
        signals = (.5*self.blocks[:, 0] + self.blocks[:, -1]).astype("<f8")
        (source/job.ENERGY).write_bytes(energy.tobytes())
        (source/job.SIGNALS).write_bytes(signals.tobytes())
        hashes = {name: job.sha(source/name) for name in (job.ENERGY, job.SIGNALS)}
        status = dict(blocks=5, digests={"gpu": hashes})
        copyfile = job.shutil.copyfile

        def copy(src, dest):
            copyfile(src, dest)
            if dest.name == damaged:
                data = dest.read_bytes()
                dest.write_bytes(bytes([data[0] ^ 1]) + data[1:])
        with ExitStack() as stack:
            stack.enter_context(patch.object(job, "_checkpoint_status", return_value=status))
            stack.enter_context(patch.object(job, "_chunk_index", return_value=self.parts))
            stack.enter_context(patch.object(job.shutil, "copyfile", side_effect=copy))
            stack.enter_context(patch.object(job, "replay", return_value=dict(status=dict(blocks=5))))
            stack.enter_context(patch.object(job, "table_bytes", return_value=b"ok"))
            job.finish(root, self.base, self.ctx.cfg, work, self.ctx)
        return hashes

    def test_copy_must_match_checkpoint_before_ledger(self):
        for name in (job.ENERGY, job.SIGNALS):
            with self.subTest(file=name):
                root = self.base/("bad-" + name)
                with self.assertRaisesRegex(ValueError, "检查点"):
                    self.finish_fixture(root, damaged=name)
                self.assertFalse((root/"gpu"/job.LEDGER).exists())
                self.assertFalse((root/"measurement.json").exists())
        root = self.base/"clean"
        hashes = self.finish_fixture(root)
        ledger = job.read(root/"gpu"/job.LEDGER)
        self.assertEqual(ledger["schema"], "single-grid-1")
        self.assertEqual({k: ledger["files"][k] for k in hashes}, hashes)
        self.assertEqual(ledger["files"][job.BLOCKS], digest(self.blocks.tobytes()))

    def test_disk_errors_do_not_publish_or_leave_digest_threads(self):
        orig = Path.open
        for reason in ("short", "disk", "close"):
            class BrokenWriter:
                def __init__(self, stream):
                    self.stream = stream

                def __enter__(self):
                    return self

                def __exit__(self, *exc):
                    self.stream.close()
                    if reason == "close":
                        raise OSError(errno.EIO, "close failed")

                def write(self, data):
                    if reason == "disk":
                        raise OSError(errno.ENOSPC, "disk full")
                    if reason == "short":
                        return self.stream.write(data[:-1])
                    return self.stream.write(data)

                def tell(self):
                    return self.stream.tell()

            def opener(path, mode="r", *a, **kw):
                stream = orig(path, mode, *a, **kw)
                return BrokenWriter(stream) if path.name == job.BLOCKS and mode == "xb" else stream

            root = self.base/reason
            with self.subTest(failure=reason), patch.object(Path, "open", opener), \
                    patch.object(job, "_HASH_PARALLEL_BYTES", 0), \
                    patch.object(job, "_HASH_TASK_BYTES", 0), \
                    patch.object(job.os, "process_cpu_count", return_value=4, create=True):
                if reason == "short":
                    with self.assertRaisesRegex(ValueError, "写入不完整"):
                        self.finish_fixture(root)
                else:
                    with self.assertRaises(OSError) as caught:
                        self.finish_fixture(root)
                    self.assertEqual(caught.exception.errno, errno.ENOSPC if reason=="disk" else errno.EIO)
            self.assertFalse((root/"gpu"/job.LEDGER).exists())
            self.assertFalse((root/"measurement.json").exists())
            self.assertFalse(any(t.name.startswith("study-sha") for t in threading.enumerate()))
        self.finish_fixture(self.base/"retry")

    def test_compact_replay_still_validates_empty_segment_hashes(self):
        self.ctx.saved_count = 0
        entries = [meta["gpu"] for _, meta in self.parts]
        for item in entries:
            item["blocks_sha256"] = digest(b"")
        args = self.ctx, self.base, None, entries, None, None, None
        job.replay_blocks(*args)
        entries[0]["blocks_sha256"] = digest(b"data from a different segment")
        with self.assertRaisesRegex(ValueError, "摘要"):
            job.replay_blocks(*args)

    def test_full_replay_with_retained_or_removed_energy_file(self):
        self.ctx.saved = None
        self.ctx.selection = lambda x: x
        self.ctx.grams = np.arange(1., 5.)
        self.ctx.regions[0].ids = np.array([0, 3])
        dest, checksum = self.assemble()
        energy = self.blocks.sum(axis=0)
        dose = (energy * (study_measure.factor(self.ctx.cfg) / 5) / self.ctx.grams).astype("<f4")
        signals = (.5*self.blocks[:, 0] + self.blocks[:, -1])[:, None]
        entries = [meta["gpu"] for _, meta in self.parts]
        for stored in (energy, None):
            job.replay_blocks(self.ctx, dest, signals, entries, stored, dose, checksum)
        dose[0] = 0.
        with self.assertRaisesRegex(ValueError, "最终剂量"):
            job.replay_blocks(self.ctx, dest, signals, entries, None, dose, checksum)

    def test_change_during_partial_read_is_rejected(self):
        for f in ("gpu.f64", "gpu.zip"):
            path = self.parts[0][0]/f
            payload = path.read_bytes()
            original = Path.open
            for modified in (payload + b"x", payload[:-1]):
                def open_changed(p, mode="r", *a, **kw):
                    if p == path and mode == "rb":
                        return io.BytesIO(modified)
                    return original(p, mode, *a, **kw)
                with self.subTest(member=f, size=len(modified)), patch.object(Path, "open", open_changed):
                    with self.assertRaisesRegex(ValueError, "增长|读取不完整"):
                        self.assemble(f"changed-{f}-{len(modified)}")

    def test_single_worker_submit_failure_never_leaves_signed_output(self):
        class RefuseSecond(job.ThreadPoolExecutor):
            def submit(self, *a, **kw):
                if getattr(self, "started", False):
                    raise RuntimeError("unavailable worker")
                self.started = True
                return super().submit(*a, **kw)
        root = self.base/"submit-failure"
        with patch.object(job, "ThreadPoolExecutor", RefuseSecond), \
                patch.object(job, "_HASH_PARALLEL_BYTES", 0), \
                patch.object(job, "_HASH_TASK_BYTES", 0), \
                patch.object(job.os, "process_cpu_count", return_value=4, create=True):
            with self.assertRaisesRegex(RuntimeError, "unavailable worker"):
                self.finish_fixture(root)
        self.assertFalse((root/"gpu"/job.LEDGER).exists())
        self.assertFalse(any(t.name.startswith("study-sha") for t in threading.enumerate()))

    def test_proof_is_streamed_with_original_zip_headers(self):
        folder, checksum = self.assemble()
        orig = Path.read_bytes
        ref = self.base/"reference.zip"
        with zipfile.ZipFile(ref, "x") as archive:
            for i,(chunk, _) in enumerate(self.parts):
                job.zip_entry(archive, f"{i:06d}.zip", (chunk/"gpu.zip").read_bytes(), False)

        def forbid_bulk(path):
            if path.name == "gpu.zip":
                raise AssertionError("unbounded read of a transport proof")
            return orig(path)
        with patch.object(Path, "read_bytes", forbid_bulk):
            streamed, other = self.assemble("streamed")
        self.assertEqual(checksum, other)
        self.assertEqual((folder/job.PROOF).read_bytes(), ref.read_bytes())
        self.assertEqual((streamed/job.PROOF).read_bytes(), ref.read_bytes())

    @unittest.skipUnless((Path(__file__).resolve().parents[1] / "docs" / "实测数据").is_dir(),
                         "External benchmark archive is not bundled with the source distribution")
    def test_archived_timings_and_receipts(self):
        data = job.st.read(Path(__file__).resolve().parents[1]/"docs"/"实测数据"/"计分发布重放.json")
        self.assertEqual(data["order"], ["A1", "B1", "A2", "B2"])
        runs = data["runs"]
        self.assertEqual(len({r["receipt_sha256"] for r in runs.values()}), 1)
        for label in data["order"]:
            run = runs[label]
            self.assertEqual(run["files"], 13)
            self.assertEqual(run["photons"], 100_900_800)
            self.assertEqual(run["bulk_bytes"], 153*153*113*196*8)
            self.assertAlmostEqual(run["publication_s"] + run["independent_replay_s"],
                                   run["with_replay_s"])
            h = run["historical"]
            self.assertAlmostEqual(h["before_final_update_outside_submissions_s"] +
                                   h["post_update_to_publish_s"], h["start_to_publish_s"]-h["submit_s"])
        def saving(field):
            return round(100*(1 - sum(runs[k][field] for k in ("B1", "B2")) /
                               sum(runs[k][field] for k in ("A1", "A2"))), 2)
        self.assertEqual(saving("publication_s"), 45.57)
        self.assertEqual(saving("independent_replay_s"), 40.49)
        self.assertEqual(saving("with_replay_s"), 44.28)


if __name__ == "__main__":
    unittest.main()
