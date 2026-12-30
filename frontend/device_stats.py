"""Read-only board telemetry for the Windows desktop, independent of transport."""
from __future__ import annotations

import csv
import os
from pathlib import Path
import subprocess
import threading
import time


def _parse(output):
    lines = output.strip().splitlines()
    if len(lines) != 1:
        return None
    try:
        index, name, load, used, total = (s.strip() for s in next(csv.reader(
            lines, skipinitialspace=True, strict=True)))
    except (ValueError, csv.Error):
        return None
    if not index.isascii() or not index.isdecimal() or len(index) > 2:
        return None
    if not name or not name.isprintable() or len(name) > 128:
        return None
    if load in ("N/A", "[N/A]", "[Not Supported]"):
        load = None
    if not all(v.isascii() and v.isdecimal() for v in (used, total, load) if v is not None):
        return None
    used, total = int(used), int(total)
    if not (0 <= used <= total and total > 0) or load is not None and int(load) > 100:
        return None
    return dict(index=int(index), name=name, utilization_pct=None if load is None else int(load),
                used_mib=used, total_mib=total)


def _read_gpu():
    # The server accepts no executable, GPU selector or query from the browser.
    # Never fall back to a program in the working directory or a case folder.
    if os.name != "nt":
        return None
    exe = Path(os.environ.get("SystemRoot", "")) / "System32" / "nvidia-smi.exe"
    if not exe.is_absolute():
        return None
    try:
        result = subprocess.run(
            [str(exe), "--id=0", "--query-gpu=index,name,utilization.gpu,memory.used,memory.total",
             "--format=csv,noheader,nounits"],
            cwd=exe.parent, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
            stderr=subprocess.DEVNULL, creationflags=subprocess.CREATE_NO_WINDOW,
            timeout=2, check=True, encoding="utf-8")
        return _parse(result.stdout)
    except (OSError, subprocess.SubprocessError, ValueError, csv.Error):
        return None


class GpuSampler:
    """Start at most one probe on demand, keeping state requests nonblocking."""
    def __init__(self):
        self._lock = threading.Lock()
        self._sample = None
        self._updated = float("-inf")
        self._pending = False

    def _refresh(self):
        result = None
        try:
            result = _read_gpu()
        finally:
            with self._lock:
                self._updated = time.monotonic()
                self._sample = result
                self._pending = False

    def snapshot(self):
        with self._lock:
            age = time.monotonic() - self._updated
            # Back off when the driver is unavailable. Never start an idle poller.
            if not self._pending and age >= (2 if self._sample else 15):
                self._pending = True
                try:
                    threading.Thread(target=self._refresh, name="gpu-readout", daemon=True).start()
                except RuntimeError:
                    self._pending = False
                    self._updated = time.monotonic()
                    self._sample = None
            return self._sample.copy() if self._sample and age < 6 else None
