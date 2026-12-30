"""Build disposable synthetic cases with the packaged Python and backend."""

from __future__ import annotations

import json
from pathlib import Path
import re
import shutil
import sys


def copy_result(fixture: Path, data: Path) -> dict:
    """Stage just one completed synthetic result and its referenced case."""
    import records
    import settings as st

    def checked(path: Path) -> Path:
        if path.resolve(strict=True) != path:
            raise ValueError(f"Fixture must not contain redirects: {path.name}")
        return path

    results = checked(fixture / "results")
    jobs = sorted(p for p in results.iterdir() if re.fullmatch(st.RUN_ID, p.name))
    if not jobs:
        raise ValueError("Expected a synthetic data root with results/<run-id>")
    job = checked(jobs[-1])
    cfg = st.read(checked(job / "request.json"))
    if cfg.get("case_id") != "ctsynthetic" or cfg.get("engine") != "gpu" or "scoring" not in cfg:
        raise ValueError("Expected the grouped ctsynthetic GPU scoring fixture")

    case = checked(fixture / "cases" / cfg["case_id"])
    staged_case = data / "cases" / case.name
    staged_case.mkdir()
    for item in case.iterdir():
        if checked(item).is_file():
            shutil.copyfile(item, staged_case / item.name)

    # Checkpoints, intermediate raw grids and unrelated runs stay outside QA.
    dest = data / "results" / job.name
    dest.mkdir()
    receipt = checked(job / "checksums.json")
    shutil.copyfile(receipt, dest / receipt.name)
    files = st.read(dest / receipt.name)["files"]
    for key in files:
        if not re.fullmatch(r"(gpu/)?[a-zA-Z0-9][a-zA-Z0-9._-]*", key):
            raise ValueError(f"Unexpected synthetic result entry: {key!r}")
        target = dest / key
        target.parent.mkdir(exist_ok=True)
        shutil.copyfile(checked(job / key), target)

    doc = records.verify(dest, data / "cases")
    if doc["config"] != cfg:
        raise ValueError("Copied fixture configuration changed")
    records.persist(dest, records.terminal(records.initial(dest), "complete", "合成验证完成。"))
    return dict(id=job.name, report=files["report.html"], dose=files["gpu.f32"],
                mass=files["dose-grid-mass.f64"])


def prepare(work: Path, fixture: Path | None = None) -> None:
    studio = Path(sys.executable).resolve().parents[1] / "Studio"
    # The runner stages only generator scripts in work/tests. Keep all application
    # imports on the packaged backend, even when a development tree is available.
    sys.path[:0] = [str(studio), str(work / "tests"), str(work)]
    import dicom_folder
    import import_case
    import records
    import roi_picker
    import synthetic_ct
    import synthetic_hospital

    if Path(import_case.__file__).resolve().parent != studio:
        raise RuntimeError("Expected the packaged Studio importer")
    data = work / "合成影像 资料"
    data.mkdir()
    records.initialize(data)
    scan = work / "仅 CT"
    synthetic_ct.write_images(scan, False)
    ct, = dicom_folder.discover(scan).choices
    assert ct.structure is None
    ct_only, created, _ = import_case.prepare(data, image=scan, selection=ct)
    assert created

    src = synthetic_hospital.create(work / "RT 配对")
    discovered = dicom_folder.discover(src)
    rs, = discovered.choices
    assert rs.structure is not None
    assert all(discovered.counts[k] > 0 for k in ("CT", "RTSTRUCT", "RTPLAN", "RTDOSE"))
    primary, targets, organs = roi_picker.suggest(rs.entries)
    ct_rt, created, _ = import_case.prepare(
        data, image=src, selection=rs, structure=rs.structure.path,
        roi=primary, targets=targets, organs=organs,
    )
    assert created and ct_only != ct_rt

    summary = dict(ct_only=ct_only, ct_rt=ct_rt, id=None, counts=dict(discovered.counts))
    if fixture is not None:
        summary.update(copy_result(fixture, data))
    dest = work.parent / "verify" / "fixture.json"
    dest.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print("Synthetic cases ready", summary["counts"], "with dose" if fixture else "viewer only")


if __name__ == "__main__":
    prepare(*(Path(arg).resolve(strict=True) for arg in sys.argv[1:]))
