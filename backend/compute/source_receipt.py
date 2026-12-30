"""Read-only cross-checks for the independent source installation."""
from __future__ import annotations

from pathlib import Path
import re


SOURCE = "a3738c440bbf33da4fad02c74329557923886bf11c9fc579c624ce2c872957e9"
REQUIRED = {
    "prefix/include/corecel/Config.hh", "prefix/include/corecel/Version.hh",
    "prefix/lib/cmake/Celeritas/CeleritasConfig.cmake",
    "combined/fingerprint.json", "loss-spline/fingerprint.json", "loss-spline/changes.json",
    "orange/rect.json", "ct-nav-v2/plan.json", "ct-nav-v2/lib/fingerprint.json",
    "ct-nav-v2/verified.json",
}
DENSITY_REQUIRED = {"ct-nav-v3/plan.json", "ct-nav-v3/lib/fingerprint.json", "ct-nav-v3/verified.json"}
DENSITY_SCRIPTS = {"rect/nav/density_header.py", "rect/nav/density_geometry.py"}
SCRIPTS = {"support/portable.py", "support/portable_base.py",
           "rect/nav/overlay.py", "rect/nav/StudioCtNav.i.hh",
           "rect/rect_input_native.py", "rect/nav/check.py", "rect/nav/host_test.cc"}


PATCHED = {
    "src/celeritas/ext/detail/GeantMicroXsCalculator.cc": "6eaa069018523c9753afe09ff1c9379752f79592eb4bab866db92f5089b78b50",
    "src/celeritas/mat/MaterialParams.cc": "7d1f8bb3c63670222e54e2910f14c1cbf0c23ebf5dc919e5ec01b9f187e310d1",
    "src/celeritas/ext/detail/GeantProcessImporter.cc": "13c177148e6025b2b1c5124d675e43ccb36dab7d5d16f07f91bbdb9e1e641586",
    "src/orange/detail/UniverseInserter.cc": "816996b1b1ce020be875b46641bcba308e156b86f7d87411cdd00a9d425c18a5",
    "src/orange/OrangeTrackView.hh": "7f07cd125d09da2f8072694e049ab6d6e18b25bb81680d52cea38bd9591685e2",
    "src/orange/StudioCtNav.i.hh": "16845ceb8c7d8ea7c0566219ef36005861ccffae9da18ff8f3ae9d155f55173d",
    "src/orange/OrangeParams.cc": "ce721bb98c75ea5a91aa171ad94b14a7d15dc073c058a68028e3068eedd51aad",
    "src/celeritas/geo/detail/BoundaryAction.cc": "e7fb480f691bcaa8e0d11e33bb48eface8f9a496d11f32a621879e293ab4762b",
}


DENSITY_PATCHED = {**PATCHED,
    "src/celeritas/geo/detail/BoundaryAction.cc": "4cae12e3bcb4f76eb856800e6e03b0f9dd5ad4c16edc57a3f94d94188286c936",
    "src/orange/OrangeParams.cc": "7a75c01656c73d72a1a7b17d54dd1797fdc2ae77f6c9c947d1b75ce5e57c6aed",
    "src/orange/StudioCtNav.i.hh": "0882d296ba98133afecc7a4d899d7982a6d414f12b748820635b6169b093104a",
}


def mapping(data, minimum=()):
    if not isinstance(data, dict) or not data or not set(minimum).issubset(data):
        return False
    for rel, digest in data.items():
        if not (type(rel) is str and type(digest) is str and re.fullmatch(r"[0-9a-f]{64}",digest)):
            return False
        parts = rel.split("/")
        if any(t in ("", ".", "..") or not re.fullmatch("[a-zA-Z0-9_.+-]+", t)
               for t in parts) or Path(rel).is_absolute():
            return False
    return True


def validate(backend, src, receipt, need):
    msg = "源码安装清单不完整，或与本程序使用的 Celeritas 版本不匹配。"
    need(receipt.get("format") == "studio-fresh-1" and receipt.get("source_hash") == SOURCE and
         mapping(receipt.get("files"), REQUIRED) and mapping(receipt.get("scripts"), SCRIPTS), msg)
    files = receipt["files"]
    if any(name.startswith("ct-nav-v3/") for name in files) or DENSITY_SCRIPTS.intersection(receipt["scripts"]):
        need(DENSITY_REQUIRED <= files.keys() and DENSITY_SCRIPTS <= receipt["scripts"].keys(), msg)
    for parent, data in ((src, receipt["scripts"]), (backend.fresh, receipt["files"])):
        for rel, digest in data.items():
            f = parent / rel
            need(f.resolve() == f, msg)
            backend.recorded(f, digest)


def inspect_plan(plan, fp, ready, need, *, indexed=False):
    msg = "重新构建的专用 CT 几何库与该份源码记录不匹配。"
    need(fp.get("label") == "studio-ct-source" and "substitutions" not in fp and
         plan.get("format") == "studio-ct-source-1" and plan.get("source_hash") == SOURCE and
         type(plan.get("objects")) is int and type(plan.get("cuda_objects")) is int and
         0 < plan["cuda_objects"] < plan["objects"] and
         plan.get("source_changes") == (DENSITY_PATCHED if indexed else PATCHED) and
         mapping(plan.get("scripts"), SCRIPTS | DENSITY_SCRIPTS if indexed else SCRIPTS), msg)
    if "arch" in ready:
        need(plan.get("arch") == ready["arch"], msg)
    need(all(ready["scripts"].get(k) == v for k,v in plan["scripts"].items()), msg)
