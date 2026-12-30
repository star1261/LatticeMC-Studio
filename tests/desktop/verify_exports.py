"""Compare desktop downloads with the verified synthetic result and its XYZ grid."""

from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path
import sys

import numpy as np


def sha(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def verify_exports(work: Path) -> None:
    verify = work.parent / "verify"
    log = (verify / "ui.log").read_text(encoding="utf-8")
    assert "PASS user flow" in log and log.rstrip().endswith("status 0")
    fx = json.loads((verify / "fixture.json").read_bytes())
    ref = work / "合成影像 资料" / "results" / fx["id"]
    out = work / "exports"
    assert sha(ref / "report.html") == fx["report"]
    assert sorted(p.suffix for p in out.iterdir()) == [".csv", ".json", ".npz"]
    record = dict(flow_assertions=log.count(" OK "), reference_report=fx["report"])
    for name in ("measurement.json", "positions.csv"):
        digest = sha(ref / name)
        assert sha(out / name) == digest, name
        record[name] = digest
    with (out / "positions.csv").open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.DictReader(stream))
        assert len(rows) > 1 and "region" in rows[0]
        record["position_records"] = len(rows)

    result = json.loads((out / "measurement.json").read_bytes())
    grid = result["grid"]
    origin = result["geometry"]["center_mm"]
    with np.load(next(out.glob("*.npz")), allow_pickle=False) as src:
        meta = json.loads(src["metadata"].item())
        assert meta["job"] == fx["id"] and meta["input_sha256"] == sha(ref / "request.json")
        assert meta["coordinates"] == "LPS" and meta["shape"] == grid["shape"]
        for key, name, field in (("dose_gpu", "gpu.f32", "dose"),
                                 ("mass_g", "dose-grid-mass.f64", "mass")):
            array = src[key]
            assert array.shape == tuple(grid["shape"]) and np.isfinite(array).all()
            digest = hashlib.sha256(array.tobytes()).hexdigest()
            assert digest == meta["array_sha256"][key] == sha(ref / name) == fx[field], key
            record[f"identical_{field}_sha"] = digest

        for i, axis in enumerate("xyz"):
            n = grid["shape"][i]
            lo, hi = grid["bounds_rel_mm"][i]
            edges = src[axis + "_edges_mm"]
            centers = src[axis + "_centers_mm"]
            assert edges.shape == (n + 1,) and centers.shape == (n,)
            assert np.all(np.diff(edges) > 0)
            expected = origin[i] + lo + grid["spacing_mm"][i] * np.arange(n + 1)
            expected[-1] = origin[i] + hi  # Last grid cell can be clipped.
            np.testing.assert_allclose(edges, expected, rtol=0, atol=1e-10)
            np.testing.assert_allclose(centers, (edges[1:] + edges[:-1]) / 2, rtol=0, atol=1e-10)
        record.update(voxels=array.size, dimensions=grid["shape"])

    (verify / "exports.json").write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
    print("Verified CSV, JSON, dose, mass and LPS coordinates", record["voxels"], "voxels")


if __name__ == "__main__":
    verify_exports(Path(sys.argv[1]))
