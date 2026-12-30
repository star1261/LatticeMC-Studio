"""Verify or install a separate CT-v3 alongside the historical library sets.

Build with python3 -m rect.nav.build build --density --out NAME --jobs 3.
The build directory must be a new location under STUDIO_CT_TMP on C:.
"""
import argparse
import json
import os
from pathlib import Path
import subprocess
import tempfile

import navigation as support
from prepare import need, tr
from rect.nav import build as nav, check, density_geometry as layouts


def run_checks(work, env):
    """Exercise ordinary native/legacy paths and every density-index fixture."""
    # Reuse the legacy and native checks saved by the completed build.
    need((work/"verified.json").is_file(),"缺少基础网格的检查记录。")
    folder = work/"lib"
    run_env = nav.load_env(env,folder)
    rows = []
    with tempfile.TemporaryDirectory(dir=work/"tmp",prefix="density-") as tmp:
        scratch = Path(tmp)
        inc = ["-I"+str(d) for d in (work/"include",nav.SRC,nav.OLD/"include")]
        host = check.build_host(scratch,run_env,inc,nav.HERE/"host_test.cc",folder)
        for count,shape,spacing in layouts.FIXTURES:
            tagged = scratch/f"indexed-{count}.json"
            tagged.write_bytes(layouts.fixture(count,shape,spacing))
            command = [host,"native",*map(str,shape),*map(str,spacing),
                       tagged,folder/"liborange.so",str(count)]
            process = subprocess.run(command, cwd=scratch, env=run_env, text=True,
                                     stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=900)
            need(process.returncode==0, f"CT-v3 校验失败 {count}\\n"+process.stdout[-1800:])
            output = process.stdout
            row, = [json.loads(line.split(" ",1)[1]) for line in output.splitlines()
                    if line.startswith("NATIVE_RESULT ")]
            rows.append(dict(count=count,tagged_sha256=nav.sha(tagged),result=row))
            print("CT-v3",count,row,flush=True)
    layouts.verify_receipt(rows,need)
    record = work/"verified.json"
    data = json.loads(record.read_text())
    data["density"] = rows
    nav.save(record,data)


def validate(root, compact):
    snapshot = support.inventory(root, compact=compact)
    be = tr.Backend()
    be.use_density_nav()
    be.nav = root
    be.doctor(require_gpu=False,include_nav=True)
    plan = tr.checked_json(root/"plan.json","CT-v3 计划")
    fp = tr.checked_json(root/"verified.json","CT-v3 记录")
    need(plan.get("sources")==nav.SOURCE_DIGEST and
         plan.get("marker_object")==nav.PINNED[nav.OLD/nav.PROCESS] and
         plan.get("v1_object")==nav.PINNED[nav.V1/"UniverseInserter.cc.o"] and
         plan.get("compilers")==[str(nav.CXX),str(check.CUDA)] and
         support.sha256("\n".join(plan["objects"]).encode()).hexdigest()==support.OBJECT_LIST,
         "CT-v3 来源、工具或编译目标清单不符。")
    need(all(row["tagged_sha256"]==support.FIXTURES[row["n"]] for row in fp["geometry"]),
         "CT-v3 历史几何记录不符。")
    nav.check_links(root/"lib",nav.environment(root))
    return snapshot


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=("check","install","verify"))
    parser.add_argument("--out",default="ct-nav-v3")
    args = parser.parse_args()
    runtime = Path(os.environ["LATTICE_RUNTIME"])
    need(runtime.is_absolute() and runtime.resolve()==runtime and runtime.is_dir(),
         "请提供已核对的本机运行库目录。")
    be = tr.Backend()
    be.use_density_nav()
    dest = runtime/"ct-nav-v3"
    need(be.nav==dest and dest.resolve()==dest,"多密度导航库目标路径不正确。")
    if args.action=="verify":
        validate(dest,True)
        print("PASS installed CT-v3")
        return
    work = nav.output_path(args.out)
    with support.locked(work):
        release,_,units = support.preflight(tr.Backend(),work)
        env = nav.workspace(work,release,units,density=True)
        need((work/"lib").is_dir(),"请先完成独立 CT-v3 编译。")
        support.evidence(work,units)
        if args.action=="check":
            run_checks(work,env)
        snapshot = validate(work,False)
        if args.action=="install":
            support.publish(work,dest,snapshot)
            need(validate(dest,True)==snapshot,"CT-v3 安装后核验失败。")
    print("PASS",args.action,flush=True)


if __name__=="__main__":
    main()
