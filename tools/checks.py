"""Run tests against the staged program, never a user's working directory."""
from __future__ import annotations
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from .workspace import (ROOT, BuildError, canonical, child, read_json, record, require, sha, write)


def environment(data):
    env = os.environ.copy()
    env.update(PYTHONDONTWRITEBYTECODE="1", PYTHONUTF8="1", OPENBLAS_NUM_THREADS="1",
               OMP_NUM_THREADS="1", LATTICE_DATA=str(data), LATTICE_RUNTIME=str(data/"runtime"))
    env.pop("PYTHONPATH", None)
    env.pop("PYTHONHOME", None)
    return env


def unittest_run(source, out, args, label):
    log = child(out,"verify/"+label+".log")
    with tempfile.TemporaryDirectory(dir=out/"tmp") as data, log.open("wb") as fd:
        proc = subprocess.run([sys.executable,"-B","-X","utf8","-m","unittest",*args],
                 cwd=source,env=environment(Path(data)),stdout=fd,stderr=subprocess.STDOUT)
    text = log.read_text("utf8",errors="replace")
    result = re.search(r"Ran (\d+) tests? in",text)
    passed = result and not proc.returncode and re.search(r"^OK(?: |$)", text,re.M)
    if not passed:
        raise BuildError(f"Failed {label}. See {log}\n{text[-680:]}")
    skips = [line for line in text.splitlines() if "... skipped " in line]
    summary = {"tests":int(result[1]),"skips":skips}
    record(child(out,"verify/"+label+".json"),summary)
    print(f"{label}: {result[1]} tests, skipped {len(skips)}",flush=True)
    return summary


def python(source, out):
    return unittest_run(source, out, ["discover","-s","tests","-p","*_test.py","-v"],"source-tests")


def historical(source, out, archive):
    """Only six specified aggregate receipts are read, in an isolated temporary directory."""
    archive = canonical(archive)
    table = read_json(source/"tests/gpu_transport/receipts.json")
    require(len(table)==5, "Unexpected receipt count")
    with tempfile.TemporaryDirectory(dir=out/"tmp",prefix="receipts-") as folder:
        stage = Path(folder)/"Studio"
        shutil.copytree(source,stage)
        for name, expected in [*table.items(), ("计分发布重放",None)]:
            receipt = child(archive,name+".json")
            require(receipt.is_file() and (not expected or sha(receipt)==expected),
                    f"Missing or inconsistent benchmark receipt: {name}")
            write(child(stage,"docs/实测数据/"+name+".json"),receipt.read_bytes())
        result = unittest_run(stage/"tests",out,["-v",
            "gpu_transport_test.GroupedTransport.test_released_transport_and_research_receipts",
            "timing_publication_test.PublicationTests.test_archived_timings_and_receipts"],
            "external-benchmarks")
        require(result["tests"]==2 and not result["skips"],"Historical receipts not tested")


def javascript(source, out):
    node = shutil.which("node")
    require(node, "Node.js not found")
    scripts = sorted((source/"tests").glob("*_test.js"))
    ui = sorted((source/"ui").rglob("*.js"))
    require(scripts and ui, "Missing frontend tests or source files")
    log = child(out,"verify/javascript.log")
    with log.open("wb") as fd:
        for args in [[p] for p in scripts]+[["--check",p] for p in ui]:
            r = subprocess.run([node,*args],cwd=source,stdout=fd,stderr=subprocess.STDOUT,timeout=90)
            require(r.returncode==0, f"Failed {args[-1].name}. See {log}")
    record(child(out,"verify/javascript.json"),
           {"tests":[p.name for p in scripts],"scripts":len(ui)})
    print(f"Frontend: {len(scripts)} suites and {len(ui)} syntax checks passed",flush=True)
