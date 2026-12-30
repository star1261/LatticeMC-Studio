"""Opt-in, isolated Windows installer tests. No application or GPU job is launched.

The unmodified Setup executable is exercised offline. Test-only C# drivers run
the Windows Forms message loop off screen, substituting disposable shortcut
folders and a per-run HKCU key. WSL discovery is read-only. Dependencies are
never installed. The only launcher modes used are --check and --check-runtime.
"""
from __future__ import annotations

from contextlib import contextmanager
import os
from pathlib import Path
import re
import shutil
import tempfile
import time
import uuid

from .installer import BLOCK, GUIDE, SETUP, SOURCE, _compile, _paths, _run
from .workspace import ROOT, child, read_json, record, require, sha, tree, write

TESTS = ROOT / "tests/installer"


def _reopen(path, mode):
    # A just-exited Windows executable may briefly remain mapped.
    for i in range(90):
        try:
            return path.open(mode)
        except PermissionError:
            if i == 89:
                raise
            time.sleep(0.16)


def _damage(root, setup, info):
    """Change only one temporary test copy. Setup must reject it before extraction."""
    bad = child(root, "Damaged.exe")
    forbidden = child(root, "forbidden-partial")
    with setup.open("rb") as src:
        with bad.open("xb") as dst:
            dst.write(src.read(info["stub"]))
        _run(root, bad, "--verify", expected=1)
        with _reopen(bad, "ab") as dst:
            shutil.copyfileobj(src, dst, BLOCK)
    for offset in (info["stub"] + 2111, info["size"] - 111):
        with _reopen(bad, "r+b") as dst:
            dst.seek(offset)
            original = dst.read(1)
            dst.seek(offset)
            dst.write(bytes([original[0] ^ 1]))
        _run(root, bad, "--extract", forbidden, expected=1)
        require(not forbidden.exists(), "Damaged download caused a partial extraction")
        with _reopen(bad, "r+b") as dst:
            dst.seek(offset)
            dst.write(original)
    require(sha(bad) == info["sha256"], "Unexpected change to the damaged file fixture")
    child(root, "Damaged.exe").unlink()


def _registration(key):
    import winreg
    try:
        with winreg.OpenKey(winreg.HKEY_CURRENT_USER, key) as record_key:
            return winreg.QueryValueEx(record_key, "InstallLocation")[0]
    except FileNotFoundError:
        return None


@contextmanager
def _isolated_key(root, run_id):
    import winreg
    key = "Software\\LatticeMC_Studio_QA_" + run_id
    require(_registration(key) is None, "Test key already in use")
    try:
        yield key
        require(_registration(key) is None, "Uninstaller left a test registration")
    finally:
        location = _registration(key)
        if location is not None:
            require(location in {str(child(root, "试装 " + i)) for i in ("01", "02", "03", "04")},
                    "Unexpected test key owner, left unchanged")
            winreg.DeleteKey(winreg.HKEY_CURRENT_USER, key)


def _check_extracted(work, target, info):
    expected = {GUIDE: info["guide_sha256"], "安装助手.exe": info["stub_sha256"]}
    for line in (work / "Payload.tsv").read_text("utf8").splitlines():
        _, checksum, _, name = line.split("\t")
        expected[name] = checksum
    require(tree(target) == expected, "Extracted files differ from the catalogue")
    _run(target, target / "LatticeMC Studio.exe", "--check")
    _run(target, target / "LatticeMC Studio.exe", "--check-runtime")
    return len(expected)


def run(out: Path) -> None:
    """Called by tools.installer.verify_full after verifying the local candidate."""
    work, proof, dist = _paths(out)
    setup = child(dist, SETUP)
    info = read_json(child(proof, "build.json"))
    needed = max(info["size"], sum(part["uncompressed"] for part in info["inputs"].values()))
    require(shutil.disk_usage(work).free > needed + 256 * 1024**2, "Not enough space for trial install")
    run_id = uuid.uuid4().hex
    evidence = child(proof, run_id)
    evidence.mkdir()
    env = dict(os.environ, LATTICEMC_QA_RUN=run_id)
    checks = {}
    summary = {"run": run_id, "sha256": info["sha256"], "checks": checks}
    with tempfile.TemporaryDirectory(prefix="qa-", dir=work) as tmp:
        root = Path(tmp)
        require(root.resolve() == root and root.parent == work and len(str(root / "试装 01")) <= 110,
                "Use a shorter build directory for the 110-character installer path limit")
        for f in (work / "Payload.tsv", work / "Identity.cs", work / "Helper.exe", SOURCE / "guide.html"):
            shutil.copyfile(f, root / f.name)
        qa, journey = (_compile(root, name, (TESTS / f"{name}.cs", TESTS / "Scope.cs"))
                       for name in ("QA", "Journey"))

        def test(label, exe, *args):
            log = _run(root, exe, *args, env=env, timeout=420)
            write(child(evidence, label + ".txt"), log)
            count = re.search(r"(?i)\bpass(?:ed)? (\d+) assertions", log)
            require(count and int(count[1]) > 0, f"Missing QA assertions: {label}")
            checks[label] = int(count[1])
            print(f"Setup QA: {label} passed ({checks[label]})", flush=True)
            return log

        with _isolated_key(root, run_id) as key:
            log = test("check", qa, "check")
            summary["wsl"] = next(line for line in log.splitlines() if line.startswith("actual "))
            _damage(root, setup, info)
            summary["rejected"] = ["truncated", "application digest mismatch", "physics digest mismatch"]
            print("Setup QA: damaged downloads rejected", flush=True)
            for percent in (4, 51, 74):
                test(f"cancel-{percent}", qa, "cancel", setup, str(percent))
            require(not list(root.glob(".lmc-*")), "Cancellation left staging files")

            for case, mode in (("01", "clean"), ("02", "preserve")):
                target = child(root, "试装 " + case)
                _run(root, setup, "--extract", target, timeout=420)
                if mode == "clean":
                    summary["extracted_files"] = _check_extracted(work, target, info)
                test("registration-" + mode, qa, "reg", target, root / "Helper.exe", mode)
                require(_registration(key) is None, "Test registration was not removed")

            for case, mode in (("03", "full"), ("04", "offline")):
                target = child(root, "试装 " + case)
                test(mode, journey, mode, case, setup)
                require(_registration(key) == str(target), "Unexpected trial registration")
                if mode == "full":
                    test("manage", journey, "manage", case)
                helper = child(root, "helper-" + case + ".exe")
                require(sha(target / "安装助手.exe") == info["stub_sha256"], "Changed installed helper")
                shutil.copyfile(target / "安装助手.exe", helper)
                action = "remove" if mode == "full" else "keep"
                test(action, journey, action, case)
                require(_registration(key) is None, "Wizard left a test registration")

        require(not list(root.rglob("*.lnk")), "Unexpected shortcuts after removal")
        require(len(list(evidence.glob("*.png"))) == 35, "Incomplete installer screen captures")
        require(root.resolve() == root and root.parent == work, "Redirected test directory")
    require(not root.exists(), "Temporary installer files were not removed")
    summary.update(assertions=sum(checks.values()), screenshots=35, clean=True)
    record(child(evidence, "summary.json"), summary)
    record(child(proof, "full.json"), summary)
    print(f"Setup QA: {summary['assertions']} checks passed, evidence in {evidence}", flush=True)
