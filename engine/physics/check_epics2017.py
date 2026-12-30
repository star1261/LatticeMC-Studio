"""在 WSL 复核正式版的 EPICS2017 数据和分派源码。只执行主机查表。"""
import argparse
import json
import math
import os
from pathlib import Path
import re
import shlex
import subprocess
import sys
import tempfile

from check_integration import HERE, ROOT, check_integration

RECORD = HERE / "epics2017-v015.json"
ELEMENTS = {"water": [18, 8, 7, 6, 1],
            "ct": [20, 19, 18, 17, 16, 15, 12, 11, 8, 7, 6, 1]}
# Completeness counts for the fixed G4EMLOW 8.8 grids. Compare observed
# differences to a tolerance, never to the rounded numbers in the README.
COUNTS = {"water": (5, 20, 16, 8618, 8868), "ct": (12, 67, 58, 27310, 28401)}
SUCCESS = "PASS EPICS2017 host model and incompatible-source rejection"
TOL = 1.e-10


def require(ok, message):
    if not ok:
        raise ValueError(message)


def fields(line, keys):
    pairs = [token.split("=", 1) for token in line.split()]
    require(all(len(pair) == 2 for pair in pairs) and [p[0] for p in pairs] == keys.split(),
            "主机程序输出字段缺失、重复或顺序不符")
    numbers = [float(pair[1]) for pair in pairs]
    require(all(math.isfinite(x) and x >= 0 for x in numbers), "主机程序返回无效数值")
    return dict(zip(keys.split(), numbers))


def parse_host(phantom, text):
    """Whitelist numerical results. Do not copy paths, environment or compiler logs."""
    lines = text.splitlines()

    def unique(prefix, keys):
        found = [s for s in lines if s.startswith(prefix)]
        require(len(found) == 1, "主机程序输出组数有误 " + prefix)
        return fields(found[0], keys)

    require(lines.count(SUCCESS) == 1, "没有通过错误数据源拒绝测试")
    data = unique("elements=", "elements shells jumps samples max_relative_error "
                  "shell_samples max_shell_relative_error")
    count_keys = ("elements", "shells", "jumps", "samples", "shell_samples")
    require(tuple(data[k] for k in count_keys) == COUNTS[phantom], "元素、壳层或核对点数不符")
    data.update({k: int(data[k]) for k in count_keys})
    data.update(unique("max_xs_relative_log_grid=", "max_xs_relative_log_grid max_atom_tv "
                       "max_sampled_shell_remainder"))
    require(all(data[k] <= TOL for k in ("max_relative_error", "max_shell_relative_error",
                "max_xs_relative_log_grid", "max_atom_tv")), "查表或元素选择差异超限")
    require(data["max_sampled_shell_remainder"] <= 1, "壳层余量超出概率范围")

    rows = [fields(s, "Z old_K_eV new_K_eV") for s in lines if s.startswith("Z=")]
    require([r["Z"] for r in rows] == ELEMENTS[phantom], "元素映射缺失、重复或顺序改变")
    require(all(min(r["old_K_eV"], r["new_K_eV"]) > 0 for r in rows), "K 层结合能无效")
    data["K_shell_eV"] = [{"Z": int(r["Z"]), "native": r["old_K_eV"], "studio": r["new_K_eV"]}
                          for r in rows]
    bone = [fields(s, "bone_keV P_Ca_given_photoelectric_G4 native candidate")
            for s in lines if s.startswith("bone_keV=")]
    require([r["bone_keV"] for r in bone] == ([4.028, 60, 6000] if phantom == "ct" else []),
            "皮质骨钙选择概率核对点不符")
    if bone:
        require((rows[0]["old_K_eV"], rows[0]["new_K_eV"]) == (4015, 4041),
                "钙吸收边不符合本版数据")
        data["bone_Ca_given_photoelectric"] = []
        for r in bone:
            g4 = r["P_Ca_given_photoelectric_G4"]
            require(0 < g4 < 1 and 0 < r["native"] < 1 and 0 < r["candidate"] < 1 and
                    abs(g4 - r["candidate"]) <= TOL, "皮质骨钙选择概率异常")
            data["bone_Ca_given_photoelectric"].append(
                dict(keV=r["bone_keV"], geant4=g4, native=r["native"], studio=r["candidate"]))
        require(bone[0]["native"] - bone[0]["candidate"] > .4, "旧版数据源对照失去区分度")
    data["incompatible_source_rejected"] = True
    return data


def run(cmd, build, env):
    return subprocess.check_output(cmd, env=env, cwd=build, text=True)


def loaded_libraries(backend, exe, build, env, exact):
    listing = run(["ldd", exe], build, env)
    require("not found" not in listing, "主机诊断程序缺少动态库")
    observed = {}
    expected = {"libceleritas.so", "libgeocel.so", "libcorecel.so", "liborange.so"}
    for name, raw in re.findall(r"^\s*(\S+)\s+=>\s+(/.+?)\s+\(0x[\da-fA-F]+\)", listing, re.M):
        if name not in expected:
            continue
        folder = backend.nav / "lib" if exact else (
            backend.orange if name == "liborange.so" else backend.libs["gpu"])
        path = folder / name
        require(name not in observed and Path(raw).resolve() == path.resolve(),
                "诊断程序动态库路径异常 " + name)
        observed[name] = backend.verified[path]
    require(set(observed) == expected, "诊断程序未加载完整的四个模型依赖库")
    return observed


def syntax_check(build, env, headers, include):
    arch = env.get("LATTICE_ARCH") or "120"
    require(re.fullmatch(r"[1-9]\d{1,2}", arch), "请将 LATTICE_ARCH 设为数字以避免检测显卡")
    names = ["src/gamma_action.cu", "src/post_queue.cu"]
    for name in names:
        fmad = ["--fmad=false"] if name.endswith("gamma_action.cu") else []
        intermediate = build / "parsed.cpp.ii"
        run([Path(env["CUDA_HOME"]) / "bin/nvcc", "--cuda", "-std=c++17", "-DNDEBUG",
             "--expt-relaxed-constexpr", *fmad, "-arch=sm_" + arch, *headers, "-I", include,
             "-I", Path(env["G4PREFIX"]) / "include/Geant4", ROOT / name, "-o", intermediate],
            build, env)
        run(["c++", "-std=c++17", "-fsyntax-only", "-x", "c++-cpp-output", intermediate],
            build, env)
        print("PASS CUDA 源码解析及主机语法检查", name, flush=True)
    return {"architecture": "sm_" + arch, "sources": names}


def verify(backend, build, check_cuda):
    sources = check_integration()
    # Share the release's read-only manifest verifier and library path selector.
    # Do not call doctor, which would query the GPU, or build the application.
    backend.check_libraries(include_nav=True)
    backend.env.update(TMPDIR=str(build), CUDA_VISIBLE_DEVICES="-1", CCACHE_DISABLE="1",
                       OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    env = backend.library_env("gpu")
    include = backend.cel / "include"
    headers = ["-DSTUDIO_CT_NAV=1", "-I", backend.nav / "include", "-I", ROOT / "rect/nav"]
    cuda = Path(env["CUDA_HOME"]) / "include"
    g4 = run(["geant4-config", "--version"], build, env).strip()
    require(g4 == "11.4.3", "需要 Geant4 11.4.3")
    require(re.search(r"^#define\s+CELERITAS_VERSION\s+0x000701\s*$",
                      (include / "corecel/Version.hh").read_text(), re.M), "需要 Celeritas 0.7.1")

    def flags(name):
        return shlex.split(run(["geant4-config", name], build, env))

    exe = build / "check_epics2017"
    run(["c++", *flags("--cflags"), "-std=c++17", "-O1", "-DNDEBUG", *headers,
         "-isystem", include, "-isystem", cuda, HERE / "Epics2017.cc", HERE / "check_epics2017.cc",
         "-o", exe, "-L", backend.orange, "-L", backend.libs["gpu"],
         "-lceleritas", "-lgeocel", "-lcorecel", "-lorange", *flags("--libs")], build, env)
    result = {"format": "studio-epics2017-host-v1", "studio": "0.15.0", "geant4": g4,
              "celeritas": "0.7.1", "em_data": "G4EMLOW 8.8 (verified subset)",
              "source_sha256": sources, "model_checks": {}, "cuda_parse_only": None}
    for phantom in ELEMENTS:
        exact = phantom == "ct"
        selected = dict(backend.library_env("gpu", exact=exact), LAB_PHANTOM=phantom)
        linked = loaded_libraries(backend, exe, build, selected, exact)
        output = run([exe], build, selected)
        print(phantom, output, sep="\n", end="", flush=True)
        metrics = parse_host(phantom, output)
        metrics["library_sha256"] = linked
        result["model_checks"][phantom] = metrics
    if check_cuda:
        result["cuda_parse_only"] = syntax_check(build, env, headers, include)
    require(check_integration() == sources, "复核期间源码已更新，请重新复核")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-cuda", action="store_true", help="解析已接入的 CUDA 源码，不启动显卡")
    parser.add_argument("--record", action="store_true", help="通过后更新 physics/" + RECORD.name)
    args = parser.parse_args()
    sys.path.insert(0, str(ROOT))
    import transport
    try:
        with tempfile.TemporaryDirectory(prefix="epics2017-") as directory:
            report = verify(transport.Backend(), Path(directory).resolve(), args.check_cuda)
        if args.record:
            payload = json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n"
            with tempfile.TemporaryDirectory(dir=HERE) as folder:
                pending = Path(folder) / RECORD.name
                pending.write_text(payload, encoding="utf-8")
                pending.replace(RECORD)
            print("已更新", RECORD.name)
    except (transport.Problem, ValueError, OSError, KeyError, subprocess.CalledProcessError) as exc:
        parser.exit(1, f"复核未通过，未写入结果文件。{exc}\n")


if __name__ == "__main__":
    main()
