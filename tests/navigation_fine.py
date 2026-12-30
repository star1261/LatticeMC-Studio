"""Read-only geometry probes against installed v2 libraries, with no GPU run.

Run inside the configured G4-Ubuntu Studio environment. The installed
fingerprint and geometry records stay untouched. These extra synthetic cases
exercise the generic navigator at finer pitches than the original ABI checks.
"""
from __future__ import annotations

import json
from pathlib import Path
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from rect.nav import build, check
import transport


def main():
    backend = transport.Backend()
    backend.doctor(require_gpu=False, include_nav=True)
    directory = backend.nav
    folder = directory / "lib"
    env = build.load_env(backend.env, folder)
    inc = ["-I"+str(path) for path in (directory / "include", build.SRC, build.OLD / "include")]
    grids = (*check.NATIVE_FIXTURES, ((21, 17, 13), (.1, .1, .1)),
             ((32, 28, 24), (.1, .125, .25)), ((120,)*3, (2.5,)*3))
    with tempfile.TemporaryDirectory(prefix="studio-nav-fine-") as tmp:
        work = Path(tmp)
        exe = check.build_host(work, env, inc, check.HERE / "host_test.cc", folder)
        for shape, spacing in grids:
            result = check.check_native(work, env, exe, folder, shape, spacing)
            print("PASS", json.dumps(result["result"], allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
