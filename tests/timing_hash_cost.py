"""Small, RAM-only comparison of two ordered digests. Writes only to stdout."""
import hashlib
import json
import os
from pathlib import Path
import platform
import statistics
import sys
from time import perf_counter, process_time
import tracemalloc
from contextlib import nullcontext
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import study_job as job


VOLUME=32<<20
WIDTHS=(4096,65536,262144,2097152)
ORDER=("serial","workers","auto","auto","workers","serial")*2


def exercise(width,mode,expected,*,memory=False):
    if mode=="auto":
        manager=job._hash_pool(VOLUME)
    elif mode=="workers":
        manager=job.ThreadPoolExecutor(max_workers=2)
    else:
        manager=nullcontext()
    # Keep both controls independent of the new per-update cutoff.
    threshold=0 if mode=="workers" else job._HASH_TASK_BYTES
    with patch.object(job,"_HASH_TASK_BYTES",threshold):
        if memory:
            tracemalloc.start()
        begin=perf_counter()
        start=process_time()
        with manager as pool:
            pair=job._BlockDigests(pool)
            for _ in range(VOLUME//width):
                payload=bytes([123])*width
                pair.update(payload)
            pair.end_segment(expected)
            if pair.whole.hexdigest()!=expected:
                raise ValueError("inconsistent whole-file digest")
        cpu=process_time()-start
        elapsed=perf_counter()-begin
        if memory:
            peak=tracemalloc.get_traced_memory()[1]
            tracemalloc.stop()
            return peak
        return dict(wall_s=elapsed,cpu_s=cpu)


def run():
    reference=hashlib.sha256()
    for _ in range(VOLUME//(1<<20)):
        reference.update(bytes([123])*(1<<20))
    expected=reference.hexdigest()
    rows=[]
    for width in WIDTHS:
        samples={k:[] for k in dict.fromkeys(ORDER)}
        for mode in ORDER:
            samples[mode].append(exercise(width,mode,expected))
        for mode,measurements in samples.items():
            rows.append(dict(width=width,mode=mode,raw=measurements,
                             wall_s=statistics.mean(r["wall_s"] for r in measurements),
                             cpu_s=statistics.mean(r["cpu_s"] for r in measurements),
                             peak_python_bytes=exercise(width,mode,expected,memory=True)))
    return dict(python=platform.python_version(),platform=platform.system(),volume=VOLUME,
                available_cpu=getattr(os,"process_cpu_count",os.cpu_count)(),order=ORDER,
                task_bytes=job._HASH_TASK_BYTES,parallel_bytes=job._HASH_PARALLEL_BYTES,
                source_sha256=job.sha(Path(job.__file__)),
                sha256=expected,rows=rows)


if __name__=="__main__":
    print(json.dumps(run(),sort_keys=True,indent=2))
