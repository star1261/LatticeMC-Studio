"""CPU-only primary-source comparison with the first archived segment.

Run under Linux/WSL with g++ and the standard Python library. No patient
imaging files are opened. Temporary primary tables stay on this machine.
"""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import zipfile

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
import beam_model


def check_archive(exe,folder,arm):
    job=folder/arm
    meta=json.loads((folder/"measurement.json").read_bytes())
    ledger=(job/"ledger.json").read_bytes()
    if hashlib.sha256(ledger).hexdigest()!=meta["devices"][arm]["ledger_sha256"]:
        raise ValueError("ledger mismatch")
    first=json.loads(ledger)["entries"][0]
    with zipfile.ZipFile(job/"proofs.zip") as proofs:
        part=proofs.read("000000.zip")
    if hashlib.sha256(part).hexdigest()!=first["proof_sha256"]:raise ValueError("proof mismatch")
    with zipfile.ZipFile(io.BytesIO(part)) as z,tempfile.TemporaryDirectory() as tmp:
        cfg=json.loads(z.read("launch/request.json"))
        plan=cfg["plan"]
        if z.read("apertures.txt")!=beam_model.source_table(plan):raise ValueError("source program changed")
        for name in ["centers.txt","apertures.txt"]+([] if cfg["spectrum"]=="mono" else ["spectrum.csv"]):
            (Path(tmp)/name).write_bytes(z.read(name))
        expected=[int(r["source_hash"]) for r in csv.DictReader(io.StringIO(z.read("packet-hashes.csv").decode()))]
        raw=subprocess.check_output([exe,str(len(cfg["points"])),*map(str,meta["geometry"]["half_mm"]),
                                     str(cfg["seed"]),str(len(expected))],cwd=tmp,text=True)
        lines=raw.splitlines()
        if list(map(int,lines[:-1]))!=expected:raise ValueError("primary digest mismatch")
        counts=list(map(int,lines[-1].split()[1:]))
        beam_model.check_samples(plan["beam"],counts,first["photons"])
        measured="beam-sampling.csv" in z.namelist()
        if measured:
            rows=csv.DictReader(io.StringIO(z.read("beam-sampling.csv").decode()))
            if counts!=[int(r["photons"]) for r in rows]:raise ValueError("angle counts mismatch")
        print("PASS",arm,plan["beam"]["mode"],len(expected),"packet hashes,",sum(counts),
              "primaries,",len(counts),"bins,","matched" if measured else "legacy proof")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results",nargs="+",type=Path)
    parser.add_argument("--arm",choices=["gpu","cpu"],default="gpu",help="Source archive to replay on CPU")
    args=parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="beam-primary-") as work:
        exe=Path(work)/"replay"
        subprocess.run(["g++","-std=c++17","-O2","-ffp-contract=off","-I",HERE.parent/"src",
                        HERE/"beam_replay.cc","-o",exe],cwd=work,check=True)
        for root in args.results:check_archive(exe,root,args.arm)
