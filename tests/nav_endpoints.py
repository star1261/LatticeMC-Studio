"""Headless CT endpoint probe using the exact selected local library.

The 9-cell axis has 0.9 cm half-width. Multiplication by nine followed by
division by nine changes the outer endpoint by one representable double.
"""
from pathlib import Path
import argparse
import os
import subprocess
import sys
import tempfile

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from rect.nav import build as nav, check, density_geometry, overlay


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--library", type=Path,required=True)
    parser.add_argument("--indexed",action="store_true")
    args=parser.parse_args()
    lib=args.library.resolve(strict=True)
    failed=False
    with tempfile.TemporaryDirectory(dir=os.environ["STUDIO_CT_TMP"],prefix="edge-check-") as tmp:
        work=Path(tmp)
        (work/"tmp").mkdir()
        env=nav.load_env(nav.environment(work),lib/"lib")
        inc=["-I"+str(p) for p in (lib/"include",nav.SRC,nav.OLD/"include")]
        exe=check.build_host(work,env,inc,nav.HERE/"host_test.cc",lib/"lib")
        for count,shape,spacing in [(5,(11,9,7),(1.2,2.,2.5)),(5,(9,9,9),(2.,)*3),
                                    (5,(9,11,7),(2.,1.2,2.5)),(5,(7,11,9),(2.5,1.2,2.)),
                                    (5,(7,5,4),(.1,.125,.25)),
                                    *(density_geometry.FIXTURES if args.indexed else ())]:
            name=work/"probe.json"
            if count==5:
                body=overlay.geometry_bytes_native(check.native_labels(shape),shape,spacing)
            else:
                body=density_geometry.fixture(count,shape,spacing)
            name.write_bytes(body)
            result=subprocess.run([exe,"native",*map(str,shape),*map(str,spacing),name,
                                   lib/"lib/liborange.so",str(count)],text=True,
                                  stdout=subprocess.PIPE,stderr=subprocess.STDOUT,env=env,cwd=work)
            print(count,shape,"PASS" if not result.returncode else result.stdout[-380:],flush=True)
            failed|=bool(result.returncode)
    return int(failed)


if __name__=="__main__":
    sys.exit(main())
