"""Best-effort local process, device and disk telemetry, separate from physics."""
from __future__ import annotations

import contextlib
import io
import json
import os
from pathlib import Path
import subprocess
import threading
import time
import zipfile

import dosegrid
import records
import study_job


def bytes_used(folder):
    total=0
    def visit(root):
        nonlocal total
        with contextlib.suppress(OSError):
            with os.scandir(root) as listing:
                for item in listing:
                    with contextlib.suppress(OSError):
                        if item.is_symlink() or getattr(item,"is_junction",lambda:False)():
                            continue
                        if item.is_dir(follow_symlinks=False):
                            visit(item.path)
                        elif item.is_file(follow_symlinks=False):
                            total+=item.stat(follow_symlinks=False).st_size
    visit(folder)
    return total


def device_memory():
    # Never run an executable found in a case folder or the current directory.
    if os.name=="nt":
        binary=Path(os.environ.get("SystemRoot",r"C:\Windows"))/"System32"/"nvidia-smi.exe"
    else:
        binary=Path("/usr/bin/nvidia-smi")
        if not binary.is_file():binary=Path("/usr/lib/wsl/lib/nvidia-smi")
    if not binary.is_absolute() or not binary.is_file():return {}
    with contextlib.suppress(OSError,subprocess.SubprocessError,ValueError):
        lines=subprocess.check_output([str(binary),"--query-gpu=index,memory.used","--format=csv,noheader,nounits"],
                timeout=2,stdin=subprocess.DEVNULL,stderr=subprocess.DEVNULL,
                creationflags=getattr(subprocess,"CREATE_NO_WINDOW",0),text=True)
        return {str(int(i)):int(m)*1048576 for i,m in (s.split(",") for s in lines.splitlines())}
    return {}


def resident(job,arm):
    """Per-arm transport high water, numeric only when a segment was sampled."""
    values=[]
    with zipfile.ZipFile(records.regular(job/arm/study_job.PROOF)) as proofs:
        for item in proofs.namelist():
            with zipfile.ZipFile(io.BytesIO(proofs.read(item))) as proof:
                if "resources.json" in proof.namelist():
                    entry=json.loads(proof.read("resources.json"))
                    n=entry.get("rss_bytes")
                    if type(n) is int and n>0:values.append(n)
    return max(values,default=None)


class Sampler:
    def __init__(self,folder,gpu):
        self.folder=folder
        self.gpu=gpu
        self.stop=threading.Event()
        self.data=dict(samples=0,disk_peak_bytes=0,host_available_start_bytes=dosegrid.available_memory(),
                       host_available_min_bytes=None,device_peak_bytes={},device_start_bytes={})

    def collect(self):
        while not self.stop.is_set():
            self.data["disk_peak_bytes"]=max(bytes_used(self.folder),self.data["disk_peak_bytes"])
            free=dosegrid.available_memory()
            if free is not None:
                low=self.data["host_available_min_bytes"]
                self.data["host_available_min_bytes"]=free if low is None else min(low,free)
            if self.gpu:
                readings=device_memory()
                if not self.data["samples"]:self.data["device_start_bytes"]=readings
                peak=self.data["device_peak_bytes"]
                for i,n in readings.items():peak[i]=max(n,peak.get(i,0))
            self.data["samples"]+=1
            self.stop.wait(1)

    def __enter__(self):
        self.worker=threading.Thread(target=self.collect,name="experiment-resources",daemon=True)
        self.started=time.monotonic()
        self.worker.start()
        return self

    def __exit__(self,*exc):
        elapsed=time.monotonic()-self.started
        self.stop.set()
        self.worker.join()
        size=bytes_used(self.folder)
        self.data.update(seconds=elapsed,final_bytes=size,disk_peak_bytes=max(size,self.data["disk_peak_bytes"]))
