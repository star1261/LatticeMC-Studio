# 桌面包的 CLHEP 对应源码与重新链接

本文仅适用于 Windows 桌面安装包。安装包免费附带下列源码和工具，源码仓库不含配套归档。路径均从安装目录算起。

计算引擎使用 Geant4 11.4.3 内置的 CLHEP 共享库和改编自 VDT 0.3.7 的数学头文件。版权归原作者和贡献者。CLHEP 适用 GNU LGPL 第 3 版，VDT 保留 LGPL 第 3 版或更新版本声明。完整条款见 `Studio/licenses/LGPL-3.0.txt` 和 `Studio/licenses/GPL-3.0.txt`。用户可以修改这些组件、重新链接，并为调试这些修改进行逆向工程。运行库按原样提供，不作适用性担保。

## 随包提供的材料

- `ThirdParty/Geant4-11.4.3-CLHEP-source.zip` 收录 [Geant4 11.4.3](https://geant4.web.cern.ch/download/11.4.3.html) 的整个 `source/externals/clhep/` 目录，含源代码、头文件、数据表、构建列表、历史与许可。另附 `source/global/management/include/G4Exp.hh`、`G4Log.hh` 及 Geant4 声明。这些文件保持原样。
- `ThirdParty/relink_clhep.py` 提供独立的编译与重新组合流程。见 `Studio/LICENSE` 第 4 条，行使 LGPL 所保障的权利时可以使用、复制和修改此工具。它复现本版 G4clhep 的 C++17 编译选项与原始链接顺序，使用上游 CMake 列表中列出的编译单元。
- `Engine/engine.tar.gz` 提供四个可动态链接的工作程序及配套共享对象。它们通过 Linux 动态加载器使用 `libG4clhep.so`。桌面界面通过独立进程调用计算引擎。清单、各文件摘要和物理数据的环境变量分别见 `Studio/engine_manifest.json`、`Physics/SOURCES.json`。

## 在独立目录中使用修改后的库

在 WSL 的 Ubuntu 24.04 x86-64 中使用 Python 3.12、G++ 13、glibc、libgomp 和 Xerces-C 3.2。只编译 CLHEP 无需 CUDA 工具包。将第一行换成实际安装目录。工作目录放在 Linux 文件系统，每次选新目录。解压后可编辑 CLHEP，再继续执行。

```bash
APP="/mnt/d/Apps/LatticeMC-Studio"
set -eu
work="$(mktemp -d)"
cd "$work"
python3 -I -B -m zipfile -e "$APP/ThirdParty/Geant4-11.4.3-CLHEP-source.zip" src
tool="$APP/ThirdParty/relink_clhep.py"
python3 -I -B "$tool" build "$work/src/source/externals/clhep" "$work/build" -j 2
python3 -I -B "$tool" stage "$work/build/libG4clhep.so" "$work/engine"
```

已有兼容共享库时可跳过编译，直接将 `stage` 的首个参数指向自己的 `libG4clhep.so`。工具读取并核对原引擎，只在新目录中组合应用与替换库。保留原始安装、校验表与已有计算记录。仅使用你信任的本地代码及库。

以下命令在本次 shell 中为独立副本选择 CPU 库，打印解析到的库路径，并运行工作程序的参数检查。正常时输出本次目录下的 `engine/lib/libG4clhep.so` 与参数用法。无参数返回 1。

```bash
e="$work/engine"
exe="$e/bin/regular/lattice_gpu"
export LD_LIBRARY_PATH="$e/orange:$e/combined:$e/lib:/usr/lib/wsl/lib"
ldd "$exe" | grep -F "$e/lib/libG4clhep.so"
"$exe" || test "$?" -eq 1
```

要实际运行计算，先把公开物理资源展开并按 `Physics/SOURCES.json` 各行的 `env` 与 `root` 设置到本次进程。可用以下方式运行一小段独立的合成水箱计算。请在本次新工作目录执行，需要额外空间。此步骤只读取随附的公开数据。

```bash
python3 -I -B - "$APP" "$exe" <<'PY'
import hashlib, json, os, pathlib, subprocess, sys, tarfile
physics = pathlib.Path(sys.argv[1]) / "Physics"
env = dict(os.environ, LAB_THREADS="2", CUDA_VISIBLE_DEVICES="-1")
data = pathlib.Path.cwd() / "data"
data.mkdir()
for row in json.loads((physics / "SOURCES.json").read_bytes()):
    path = physics / row["file"]
    with path.open("rb") as fp:
        if hashlib.file_digest(fp, "sha256").hexdigest() != row["sha256"]:
            raise SystemExit("Unexpected physics file " + path.name)
    with tarfile.open(path) as archive:
        archive.extractall(data, filter="data")
    env[row["env"]] = str(data / row["root"])
subprocess.run([sys.argv[2], "mt", "120", "2", "42", "43", "stats"], env=env, check=True)
PY
```

其他组合使用同一动态链接机制。GPU 水箱选择 `orange:loss-spline:lib`，CT 导航选择 `ct-nav-v2/lib:lib` 或 `ct-nav-v3/lib:lib`。每段均相对于独立副本的 `engine` 目录，请使用绝对路径。媒体版本程序使用 v3。保留主机的 WSL 驱动库路径。

运行修改版时请单独记录库的版本和摘要，使用新输出目录。标准工作台继续校验官方构建，独立重组不会改变默认启动入口或把修改后的结果标作原引擎结果。上述说明不授予其他独立运行库的额外许可。
