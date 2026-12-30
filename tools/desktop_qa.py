"""Run isolated Windows desktop regressions against a built or extracted app."""

from __future__ import annotations

from contextlib import contextmanager
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import time

from .workspace import ROOT, BuildError, canonical, child, read_json, record, require

TESTS = ROOT / "tests" / "desktop"
DLLS = ("Microsoft.Web.WebView2.Core.dll", "Microsoft.Web.WebView2.WinForms.dll",
        "WebView2Loader.dll")
GENERATORS = ("synthetic_ct.py", "synthetic_rois.py", "synthetic_hospital.py")


@contextmanager
def scratch(run_dir: Path):
    owned = tempfile.TemporaryDirectory(dir=run_dir, prefix="work-")
    try:
        yield owned.name
    finally:
        # WebView2 can hold profile files briefly after its hidden form closes.
        for attempt in range(31):
            try:
                owned.cleanup()
                break
            except PermissionError:
                if attempt == 30:
                    raise
                time.sleep(0.2)


def run(app: Path, probe: Path, source: Path, out: Path, fixture: Path | None = None) -> None:
    """Exercise the hidden PROBE build. An explicit grouped synthetic result adds dose exports."""
    require(os.name == "nt", "Desktop QA requires Windows and the WebView2 runtime")
    app, probe, source, out = map(canonical, (app, probe, source, out))
    qa = child(out, "desktop-qa")
    python = child(app, "Desktop/python.exe")
    require(python.is_file() and child(app, "Studio/server.py").is_file(), f"Incomplete app: {app}")
    require(probe.is_file() and probe.name.lower() == "uiprobe.exe", "Expected a built UIProbe.exe")
    inputs = [app, source]
    if fixture is not None:
        fixture = canonical(fixture)
        require(child(fixture, "results").is_dir(), "Expected the root of a synthetic result fixture")
        inputs.append(fixture)
    require(not any(qa.is_relative_to(p) for p in inputs), "Keep desktop QA outside all inputs")

    qa.mkdir(parents=True, exist_ok=True)
    # Never reuse or clear a previous run. Only this invocation's temporary
    # directory owns a profile, synthetic data, staged binaries and downloads.
    run_dir = Path(tempfile.mkdtemp(dir=qa, prefix="run-"))
    verify = run_dir / "verify"
    verify.mkdir()
    print(f"Desktop QA: {verify}", flush=True)
    with scratch(run_dir) as tmp:
        work = Path(tmp)
        for name in DLLS:
            shutil.copyfile(child(app, name), work / name)
        exe = work / "UIProbe.exe"
        shutil.copyfile(probe, exe)
        (work / "tests").mkdir()
        for name in GENERATORS:
            shutil.copyfile(child(source, "tests/" + name), work / "tests" / name)

        env = {k: v for k, v in os.environ.items()
               if not k.upper().startswith(("LATTICE_", "LATTICEMC_", "WEBVIEW2_", "PYTHON"))}
        env.update(TEMP=tmp, TMP=tmp, TMPDIR=tmp, LATTICE_DATA=str(work / "合成影像 资料"),
                   LATTICEMC_VIEWER="1", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")

        def execute(name, command, timeout=90):
            log = verify / (name + ".log")
            with log.open("xb") as stream:
                try:
                    code = subprocess.run(command, cwd=work, env=env, check=False, timeout=timeout,
                                          stdout=stream, stderr=subprocess.STDOUT,
                                          creationflags=subprocess.CREATE_NO_WINDOW).returncode
                except subprocess.TimeoutExpired as exc:
                    raise BuildError(f"Desktop {name} timed out. See {log}") from exc
            require(code == 0, f"Desktop {name} exited with {code}. See {log} and {verify}")

        def script(name, *args):
            execute(name, [python, "-I", "-B", "-X", "utf8", TESTS / (name + ".py"), *args])

        script("fixture", work, *([fixture] if fixture is not None else []))
        execute("probe", [exe, app], timeout=180)
        script("guard", verify)
        log = (verify / "ui.log").read_text(encoding="utf-8")
        require(log.rstrip().endswith("status 0") and "PASS user flow" in log and
                "OK window close stopped HTTP service" in log, f"Incomplete probe run: {verify}")
        summary = dict(flow_assertions=log.count(" OK "), shutdown=read_json(verify / "busy-shutdown.json"),
                       mode="viewer" if fixture is None else "full")
        if fixture is not None:
            script("verify_exports", work)
            summary["exports"] = read_json(verify / "exports.json")
    record(verify / "summary.json", summary)
    print(f"Desktop {summary['mode']} passed: {summary['flow_assertions']} UI checks, "
          f"{len(summary['shutdown'])} shutdown checks. See {verify}", flush=True)
