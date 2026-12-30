"""Seal private release outputs or verify an unpacked, pinned reference engine."""
from __future__ import annotations

from collections import Counter
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tarfile

from tools.workspace import PACK, check_native_paths, child, read_json, record, require, sha, tree


def sections(path):
    """Check that stripping a build-time search path leaves program contents intact."""
    text = subprocess.check_output(["readelf", "-WS", path], text=True)
    pattern = r"^\s*\[\s*\d+\]\s+(\.text|\.nv_fatbin|\.nvFatBinSegment|\.rodata|\.init|\.fini)\s+\S+\s+\w+\s+(\w+)\s+(\w+)"
    hashes = {}
    with path.open("rb") as f:
        for label, offset, size in re.findall(pattern, text, re.M):
            f.seek(int(offset, 16))
            hashes[label] = hashlib.sha256(f.read(int(size, 16))).hexdigest()
    require(".text" in hashes, f"Invalid ELF file {path}")
    return hashes


def binary(source, dest):
    dest.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(source, dest)
    require(sha(source) == sha(dest), f"Invalid binary copy: {dest}")
    def dynamic():
        return subprocess.check_output(["readelf", "-d", dest], text=True)

    if re.search(r"RPATH|RUNPATH", dynamic()):
        before = sections(dest)
        subprocess.run(["cmake", "-Dfile=" + str(dest), "-P",
                        Path(__file__).with_name("remove-rpath.cmake")], check=True)
        require(not re.search(r"RPATH|RUNPATH", dynamic()) and sections(dest) == before,
                f"Search path removal changed executable sections: {dest}")
    dest.chmod(0o500)
    return sha(dest)


def cuda_coverage(engine, files, reference, dumper):
    coverage = {}
    by_hash = {}
    for name, approved in reference.items():
        key = files[name]
        if key not in by_hash:
            evidence = {"sha256": key}
            for mode, label in [("-lelf", "sass"), ("-lptx", "ptx")]:
                result = subprocess.run([dumper, mode, engine / name], text=True,
                                        stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
                entries = re.findall(r"\.(sm_[\da-z]+)\.(?:cubin|ptx)\s*$", result.stdout, re.M)
                counts = dict(Counter(entries))
                require(counts == approved[label] and (result.returncode == 0 or
                        (name.endswith("/libgeocel.so") and "does not contain" in result.stdout)),
                        f"Unexpected {label} coverage in {name}: {counts}, {result.stdout[:100]}")
                evidence[label] = counts
            by_hash[key] = evidence
        coverage[name] = by_hash[key]
        require(all(coverage[name][k] == approved[k] for k in ("sass", "ptx")),
                f"CUDA image mismatch in {name}")
    return coverage


def loader_checks(engine, files, libraries):
    """Check 12 worker combinations, four libaccel entries and one CUDA probe."""
    tested = 0
    for name in files:
        if name == "bin/device_check":
            modes = ["probe"]
        elif name.startswith("bin/"):
            modes = ["cpu", "gpu", "ct-nav-v3" if "-media" in name else "ct-nav-v2"]
        elif name.endswith("/libaccel.so"):
            parent = name.split("/")[0]
            modes = [{"combined": "cpu", "loss-spline": "gpu"}.get(parent, parent)]
        else:
            continue
        for mode in modes:
            if mode == "probe":
                roots = []
            elif mode in ("cpu", "gpu"):
                roots = [engine / "orange", engine / ("combined" if mode == "cpu" else "loss-spline")]
            else:
                roots = [engine / mode / "lib"]
            paths = os.pathsep.join(map(str, [*roots, engine / "lib"]))
            env = dict(PATH="/usr/bin:/bin", LD_LIBRARY_PATH=paths, LC_ALL="C", CUDA_VISIBLE_DEVICES="-1")
            raw = subprocess.check_output(["ldd", engine / name], env=env, text=True)
            require("not found" not in raw, f"Missing dependency in {name} ({mode})")
            deps = {}
            for lib, value in re.findall(r"^\s*(\S+)\s+=>\s+(/.+?)\s+\(0x[\da-fA-F]+\)", raw, re.M):
                path = Path(value).resolve()
                deps[lib] = path
                if lib.startswith(("libG4", "libcudart")):
                    ok = path == engine / "lib" / lib
                elif lib in libraries:
                    ok = path == next((p / lib for p in roots if (p / lib).is_file()), None)
                else:
                    ok = path.is_relative_to("/usr/lib") or path.is_relative_to("/lib")
                require(ok, f"Unexpected dependency in {name} ({mode}): {lib} => {path}")
            if mode != "probe":
                require(set(libraries).intersection(deps) == set(libraries) - {Path(name).name}
                        and "libG4global.so" in deps, f"Incomplete library set in {name} ({mode})")
            if name.startswith("bin/"):
                require("libcudart.so.12" in deps, f"Missing CUDA runtime in {name}")
            tested += 1
    require(tested == 17, "Incomplete loader validation")
    print(f"Verified {tested} loader configurations", flush=True)


class ArchiveDigest:
    """Hash the exact gzip stream even when audit mode has no output file."""
    def __init__(self, output):
        self.output = output
        self.hash = hashlib.sha256()
        self.size = 0

    def write(self, data):
        self.hash.update(data)
        self.size += len(data)
        if self.output:
            return self.output.write(data)
        return len(data)

    def flush(self):
        if self.output:
            self.output.flush()


def archive(engine, files, output=None):
    sink = ArchiveDigest(output)
    total = 0
    with gzip.GzipFile(filename="", fileobj=sink, mode="wb", compresslevel=4, mtime=0) as z:
        with tarfile.open(fileobj=z, mode="w|", format=tarfile.USTAR_FORMAT) as tar:
            for name in sorted(files):
                path = child(engine, name)
                item = tarfile.TarInfo("engine/" + name)
                item.size = path.stat().st_size
                total += item.size
                item.mode = 0o400 if name.endswith((".json", ".hh")) else 0o500
                with path.open("rb") as f:
                    tar.addfile(item, f)
    indexed = {"engine/" + k: h for k, h in files.items()}
    canonical = json.dumps(indexed, sort_keys=True, separators=(",", ":")).encode()
    return dict(sha256=sink.hash.hexdigest(), bytes=sink.size, root="engine", count=len(files),
                tree=hashlib.sha256(canonical).hexdigest(), unpacked=total)


def validate_programs(args, lock, inputs, probe_hash):
    receipt = read_json(child(args.programs, "programs.json"))
    programs = child(args.programs, "bin")
    require(receipt == dict(arch=lock["arch"], probe=probe_hash, inputs=inputs, binaries=tree(programs),
                            libraries=tree(args.libraries)),
            "Program inputs, dependencies or executables have changed since compilation")
    require(set(receipt["binaries"]) == {name[4:] for name in lock["files"] if name.startswith("bin/")},
            "Incomplete program set")
    return programs, receipt["binaries"]


def assemble(args, engine, support, lock, programs, hashes):
    from rect.nav import density_geometry

    def dump(path, values):
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("x", encoding="utf-8") as f:
            f.write(json.dumps(values, indent=1, sort_keys=True) + "\n")
        return sha(path)

    def library_set(folder):
        return {name: binary(child(fresh, folder + "/" + name), engine / folder / name)
                for name in tr.LIBS}

    tr, fresh = support.tr, args.libraries
    g4 = Path(subprocess.check_output(["geant4-config", "--prefix"], text=True).strip())
    require(subprocess.check_output(["geant4-config", "--version"], text=True).strip()
            == lock["physics"]["Geant4"], "Geant4 version mismatch")
    nvcc = Path(shutil.which("nvcc") or "").resolve()
    require(nvcc.is_file(), "Missing CUDA toolkit")
    for name, expected in lock["files"].items():
        target = child(engine, name)
        if name.startswith("bin/"):
            src = child(programs, name[4:])
            require(binary(src, target) == hashes[name[4:]],
                    f"Release executable still has an RPATH or changed during sealing: {name}")
        elif name.startswith("lib/"):
            src = (nvcc.parent.parent / "lib64" / target.name if target.name == "libcudart.so.12"
                   else g4 / "lib" / target.name)
            require(binary(src, target) == expected, f"Unapproved runtime library: {name}")
        elif name.startswith("prefix/"):
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(child(fresh, name), target)

    for label in ("combined", "loss-spline"):
        manifest = read_json(child(fresh, label + "/fingerprint.json"))
        require(manifest["source"] == tr.IMPORTS and manifest["label"] == label and
                manifest["libraries"] == support.library_hashes(fresh / label),
                f"Invalid physics library receipt: {label}")
        manifest["libraries"] = library_set(label)
        dump(engine / label / "fingerprint.json", manifest)
    changes = read_json(child(fresh, "loss-spline/changes.json"))
    require(changes == tr.LOSS, "Unexpected loss-spline change")
    dump(engine / "loss-spline/changes.json", changes)

    orange = read_json(child(fresh, "orange/rect.json"))
    require(orange["base"] == support.library_hashes(fresh / "combined") and
            orange["library"] == sha(child(fresh, "orange/liborange.so")) and
            all(orange[k] == v for k, v in tr.ORANGE.items()) and orange["objects"] > 60,
            "Unexpected ORANGE receipt")
    orange.update(base=support.library_hashes(engine / "combined"),
                  library=binary(fresh / "orange/liborange.so", engine / "orange/liborange.so"))
    dump(engine / "orange/rect.json", orange)

    for name in ("ct-nav-v2", "ct-nav-v3"):
        stage = child(fresh, name)
        indexed = name == "ct-nav-v3"
        abi = tr.DENSITY_ABI if indexed else tr.CT_ABI
        headers = tr.DENSITY_HEADERS if indexed else tr.CT_HEADERS
        plan = read_json(child(stage, "plan.json"))
        meta = read_json(child(stage, "lib/fingerprint.json"))
        verified = read_json(child(stage, "verified.json"))
        require(plan["arch"] == lock["arch"] and plan["abi"] == meta["abi"] == abi and
                plan["source_hash"] == tr.source_receipt.SOURCE and
                plan["source_changes"] == lock["patches"][name] and
                plan["scripts"] == support.scripts() and plan["overlay"] == headers == support.headers(stage / "include")
                and plan["release"] == support.library_hashes(fresh / "loss-spline")
                and meta["label"] == "studio-ct-source" and meta["plan"] == sha(stage / "plan.json")
                and plan["objects"] == len(meta["object_hashes"])
                and meta["libraries"] == support.library_hashes(stage / "lib")
                and verified["manifest"] == sha(stage / "lib/fingerprint.json"),
                f"Unverified library or build inputs: {name}")
        if indexed:
            density_geometry.verify_receipt(verified.get("density"), tr.need)
        tr.source_receipt.inspect_plan(plan, meta, dict(scripts=plan["scripts"]), tr.need, indexed=indexed)
        for rel, expected in headers.items():
            dest = engine / name / "include" / rel
            dest.parent.mkdir(exist_ok=True, parents=True)
            shutil.copyfile(child(stage, "include/" + rel), dest)
            require(sha(dest) == expected, "CT header changed while copying")
        meta["libraries"] = library_set(name + "/lib")
        plan["release"] = support.library_hashes(engine / "loss-spline")
        meta["plan"] = dump(engine / name / "plan.json", plan)
        verified["manifest"] = dump(engine / name / "lib/fingerprint.json", meta)
        dump(engine / name / "verified.json", verified)


def check_or_seal(args, support, lock, inputs, probe_hash):
    dumper = shutil.which(args.cuobjdump)
    require(dumper, "Provide the CUDA 12.9 cuobjdump executable with --cuobjdump")
    audit = args.action == "audit"
    if audit:
        engine = args.engine
        require(inputs == read_json(PACK / "compiled.lock.json"), "Compiled input changed")
    else:
        engine = args.out / "engine"
        programs, hashes = validate_programs(args, lock, inputs, probe_hash)
        assemble(args, engine, support, lock, programs, hashes)
    files = tree(engine)
    require(files.keys() == lock["files"].keys(), "Unexpected engine file list")
    if audit:
        require(files == lock["files"], "Unapproved reference binary or metadata")
    for name in files:
        check_native_paths(name, (engine / name).read_bytes())
    coverage = cuda_coverage(engine, files, lock["coverage"], dumper)
    print("Verified CUDA coverage for", len(coverage), "files", flush=True)
    loader_checks(engine, files, support.tr.LIBS)
    if audit:
        require(coverage == lock["coverage"] and archive(engine, files) == lock["engine"],
                "Repacked archive or CUDA coverage differs from the approved reference")
        print("Verified reference archive", lock["engine"]["sha256"])
        return
    path = args.out / "engine.tar.gz"
    with path.open("xb") as f:
        row = archive(engine, files, f)
    with tarfile.open(path, "r|gz", bufsize=2**17) as tar:
        observed = {}
        for entry in tar:
            require(entry.isfile() and entry.name not in observed, f"Unexpected entry: {entry.name}")
            observed[entry.name] = hashlib.file_digest(tar.extractfile(entry), "sha256").hexdigest()
    require(observed == {"engine/" + name: h for name, h in files.items()} and sha(path) == row["sha256"],
            "Candidate archive did not round-trip")
    record(args.out / "engine.candidate.json", dict(lock, engine=row, files=files, coverage=coverage))
    record(args.out / "compiled.candidate.json", inputs)
    print("Candidate only, approved locks untouched:", path, row["sha256"])
