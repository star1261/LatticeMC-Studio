# 从源码构建计算引擎

## 新电脑的操作顺序

1. 在 Windows x64 安装带 pip 和 venv 的 Python 3.14。按[快速上手](../README.md#快速上手)准备虚拟环境。后续命令假设 `$py` 指向该环境的 Python。
2. 准备 [WSL 2](https://learn.microsoft.com/zh-cn/windows/wsl/install) 和独立的 Ubuntu 24.04 x86_64。Windows 端需安装能在 WSL 中运行 CUDA 12.9 的 NVIDIA 驱动。参见 [NVIDIA 的 WSL 指南](https://docs.nvidia.com/cuda/wsl-user-guide/index.html)。建议为 Linux 构建和下载缓存预留至少 20 GiB 可用空间。WSL 的虚拟磁盘在哪个盘，原生编译就占用哪个盘。
3. 在 PowerShell 的仓库根目录逐条执行。将示例发行版名称替换成第一条命令显示的名称。每步应以退出码 0 结束。

```powershell
wsl.exe --list --verbose
$linux = "Ubuntu-24.04"
wsl.exe -d $linux --exec nvidia-smi
& $py -B .\studio.py bootstrap --wsl $linux --install-deps
& $py -B .\studio.py smoke
& $py -B .\studio.py run
```

只在信任下载的源码后执行。Windows 入口使用选定发行版的 root 用户。显式指定 `--install-deps` 会调用该发行版的 apt 安装开发依赖，按需启用 NVIDIA 的 WSL 软件源。脚本不安装 Linux 显卡驱动，不改默认发行版。工具链已就绪时省略此选项。可用 `--jobs 4` 限制并发量。代码按 CUDA 设备 0 的计算能力选择单架构目标，并检查 NVCC 支持的目标列表。遇到不支持的设备会停止。CPU 参考模式也要链接同一套 CUDA、Celeritas 和 Geant4 库。没有 NVIDIA 设备的纯 CPU 环境尚不在此流程的验证范围内。

## 构建内容和文件位置

[构建入口](../tools/source_build.py)调用[独立安装脚本](../tools/native/bootstrap.py)。它从[锁定的公开地址与 SHA-256 清单](../tools/native/upstream.json)取得 [Geant4 11.4.3 与默认物理数据](https://geant4.web.cern.ch/download/11.4.3.html)和 [Celeritas 0.7.1](https://github.com/celeritas-project/celeritas/releases/tag/v0.7.1)。编译启用 GDML、多线程、CUDA、ORANGE 和双精度。安装程序会生成 CT-v2、CT-v3 所需的头文件、五个共享库的各套变体与几何测试输入。校验编译依赖、材料映射、能损修正、导航接口、网格中心、边界与斜射线，再发布 `ready.json`。所有目标文件和安装记录在当前机器上重新产生。

| 位置 | 内容 |
| --- | --- |
| Ubuntu 的 `/opt/latticemc-source/0.15` | 默认独立前缀，含公开缓存、源码、Geant4、物理数据与 `runtime`。可用 `--prefix /opt/my-study/v1` 选择新目录 |
| 前缀下的 `logs` 和 `runtime/work-fresh-v1/*.log` | 系统依赖、Geant4 和 Celeritas 的构建记录 |
| 前缀下的 `runtime/fresh-v1` 和 `runtime/cache` | 已校验的源代码运行库及按工作台源码路径区分的可执行文件 |
| Windows 的 `out/verify/source-runtime.json` | 全部构建与跨系统检查通过后保存的发行版及前缀。只对当前输出目录生效 |
| Windows 的 `out/tmp/transport-*` 和 `out/verify/transport-smoke.json` | 独立合成算例、可打开的报告和最近一次通过的功能测试摘要 |

默认使用 `out`。若改变了 `LATTICEMC_OUT`，请保持各条命令使用同一目录。移动源码后，重新运行构建命令可重建该路径的引擎缓存。选择过其他运行库时，先检查环境变量或 `.studio-local.toml` 中的 `wsl` 与 `runtime`。显式选择优先于已保存的配对。不要把不同发行版的路径混用。

## 如何判断已跑通

- `studio.py native --doctor` 只检查计算环境和实际动态链接。成功的编译或环境检查无法代替实际计算。
- `studio.py smoke` 生成等效水箱和多密度合成 CT，通过工作台同一个任务入口对每个模型各运行一次 Geant4 CPU 与 CUDA GPU。水箱使用七个球，第二例使用模拟的 HU 曲线和 Woodcock 追踪。检查相同光子输入、非负有限且非零的三维剂量、体素能量与质量换算、报告和校验记录。两种输运的随机历史允许不同。该检查不要求体素逐位相同。
- 查看每个任务目录的 `report.html`、`measurement.json` 和驱动日志，或查看 `transport-smoke.json` 中的设备名、GPU 输运步数、光子数、沉积能量和非零体素数。测试目录与日常工作台数据分开。结果仅用于判断软件链路能否运行。
- 小样本测试、显卡架构预检和跨设备剂量学验证是不同的工作。在目标显卡上请重新运行功能测试。具体机器模型、能谱和绝对剂量标定需要独立的研究验证。

## 缓存和恢复

若已备好公开归档，使用 `--archives` 指向包含清单原文件名的 Windows 文件夹。仅接受摘要匹配的源码包、数据包和 NVIDIA 软件源包。系统编译工具和 CUDA 需单独准备。下面的离线命令要求工具链已安装，且本机缓存或指定文件夹已包含所有计算归档。

```powershell
& $py -B .\studio.py bootstrap --wsl $linux --offline --archives "D:\PublicArchives"
```

中断后可使用相同参数重跑。脚本验证下载缓存，使用 Ninja 增量编译，复核已完成的库。如果更换显卡架构、编译器或引擎输入导致校验失败，请使用新的 `--prefix`，保留旧安装和对应源码。不要替换校验值或手工拼接不同版本的库。编译时内存紧张可降低 `--jobs`。若 `nvidia-smi` 失败，请先检查 Windows 驱动和 WSL 2 状态。工作台浏览和模拟使用同一个输出目录锁，执行构建前应退出工作台。

## 已有旧环境

常规开发先运行 `python -B studio.py native --doctor`，再按需执行 `--build`。两个命令都不做粒子输运。桌面包默认使用[已锁定的引擎](../packaging/engine.lock.json)，无需为每次界面改动重编 CUDA。

在仓库根目录运行。入口按[源文件映射](../packaging/source-map.json)生成 `out/source/Studio`。设置 `LATTICEMC_OUT` 或本机 `.studio-local.toml` 的 `out` 后，`out` 替换为所选构建目录。请编辑仓库中的 `engine`、`backend` 等源码目录，生成目录由构建程序管理。

[tools/native.py](../tools/native.py) 在未指定发行版且没有成功的安装记录时，Windows 默认通过 `wsl.exe -d G4-Ubuntu -u root --exec` 调起 Bash，进入生成目录并保留参数边界、标准输入输出和退出码。在 WSL 中直接调用 Bash。对旧安装，[run.sh](../engine/run.sh) 加载当前 WSL 用户可信的 `~/.config/latticegpu/studio.sh`，缺省回退到 `0.3.sh`。本地配置需提供 Geant4、Celeritas、CUDA 和对应物理数据。见[基础库准备](../engine/support/README.md)与[导航库核验](../engine/support/导航库.md)。

`LATTICE_RUNTIME` 指向含 `ct-nav-v2` 的运行库父目录，多密度和特定外边界几何还需 `ct-nav-v3`。Windows 可使用本机盘符绝对路径，WSL 使用 Linux 绝对路径。同名环境变量优先于本机 `.studio-local.toml` 的 `runtime`。两者均未设置时沿用 WSL 配置和原脚本的相对目录约定。

`--doctor` 只读核对运行库。编译和任务会在 `LATTICE_RUNTIME/cache` 建立按源码位置区分的缓存，并取得原有构建锁。对已有的双导航库安装，可在 PowerShell 这样隔离编译缓存。请先把当前窗口的 `LATTICE_RUNTIME` 设置为已核验的 Windows 运行库目录。

```powershell
$original = $env:LATTICE_RUNTIME
if (-not $original) { throw '请先指定已核验的 LATTICE_RUNTIME' }
python -B studio.py native --doctor
if ($LASTEXITCODE) { throw '运行库检查未通过' }
$private = Join-Path (Split-Path -Parent $original) ("Studio-build-" + [guid]::NewGuid().ToString('N'))
New-Item -ItemType Directory -Path $private -ErrorAction Stop | Out-Null
foreach ($name in 'ct-nav-v2','ct-nav-v3') {
    Copy-Item -LiteralPath (Join-Path $original $name) -Destination $private -Recurse -ErrorAction Stop
}
try {
    $env:LATTICE_RUNTIME = $private
    python -B studio.py native --build
    if ($LASTEXITCODE) { throw '编译或链接检查未通过' }
} finally {
    $env:LATTICE_RUNTIME = $original
}
```

该示例适用于传统目录结构。带有 `fresh-v1/ready.json` 的独立单架构安装应使用其完整目录，保留私有前缀和构建收据。编译成功时，原脚本会输出 `PROGRESS 76`。日志位置在 `PROGRESS 1` 行。任务模式例如 `python -B studio.py native --job <任务目录>`，目录应由工作台创建。常驻会话继续使用原协议。

入口参数和路径转换可在仓库根目录运行 `python -B -m unittest discover -s tools/native -p test_entry.py` 单独检查。该检查使用模拟子进程，无需显卡或编译工具。

## 多架构发布候选

[release.py](../tools/native/release.py) 在 WSL 中独立运行。需要 Python 3.11 或更新版本、CMake、Ninja、GCC、binutils、nlohmann_json、Geant4 11.4.3、Celeritas 0.7.1 原始发布源码，以及含 NVCC 和 `cuobjdump` 的 CUDA 12.9。封装会对照锁文件核对 Geant4 及 CUDA Runtime 12.9.79 的实际文件摘要。缺少依赖会停止，工具不联网下载。

头文件会从上游源码生成。可选参数 `--headers` 只对照已有头文件，不用于编译。先用源码模式生成兼容目录。在同一仓库根目录打开 WSL Bash，加载上文的可信环境配置，导出 `G4LAB`、`Geant4_DIR`、`CELERPREFIX` 及 Linux 路径形式的 `LATTICE_RUNTIME`。下面沿用默认构建目录和参考源码相对位置。若 Windows 入口使用了自定义构建目录，请在 Bash 中也指定其对应的 Linux 绝对路径。为防止编译路径进入交付件，请在由构建账户可写、路径不含设备或用户名称的 Linux 本地目录中编译，例如预先准备好的 `/build/latticemc`。推荐使用存放在 D 盘的 WSL 发行版。请为每次完整构建选新目录，避开空格和链接。封装和桌面构建均会检查所有引擎文件中的本机路径。

```bash
set -e
out="${LATTICEMC_OUT:-$PWD/out}"
work="/build/latticemc/native-$(date +%Y%m%d-%H%M%S)"
mkdir "$work"
mkdir "$work/tmp"
src="$work/source"
cp -R "$out/source/Studio" "$src"
export TMPDIR="$work/tmp" TMP="$work/tmp" TEMP="$work/tmp"
release=(python3 -B -S tools/native/release.py --source "$src")
base=(--out "$work/libs" --celeritas "$G4LAB/src/celeritas-0.7.1")
"${release[@]}" preflight "${base[@]}"
"${release[@]}" libraries "${base[@]}" --jobs 3
fresh="$work/libs/fresh-v1"
"${release[@]}" configure --libraries "$fresh" --out "$work/configure"
"${release[@]}" programs --libraries "$fresh" --out "$work/programs" --jobs 3
"${release[@]}" seal --libraries "$fresh" --programs "$work/programs" --out "$work/candidate"
```

| 阶段 | 检查和输出 |
| --- | --- |
| `preflight` | 只读核查 1,873 份 Celeritas 编译输入、补丁、原始头文件和 NVCC 目标架构。 |
| `libraries` | [构建适配器](../tools/native/libraries.py) 复用 `support/portable.py` 与 `rect/nav`，生成物理库、ORANGE、CT-v2、CT-v3 并执行合成几何检查。该目录专供发布构建使用。 |
| `configure` | 可单独运行于已有多架构 `fresh-v1`，核对四组 CMake 配置各 17 个 CUDA 编译单元，保留 `commands/*.json`。 |
| `programs` | 编译两种 CT 接口各自的普通和分量计分程序，以及[显卡自检](../tools/native/probe.cu)。记录程序、源码和依赖摘要。 |
| `seal` | [封装脚本](../tools/native/seal.py) 在副本上移除构建搜索路径，核对 ELF 代码段、26 项 CUDA 覆盖记录和 17 种动态链接组合，再写出并回读 `engine.tar.gz`。 |

主机几何探针使用 `support/navigation.py` 中的发布版摘要。四个架构分别为 SM 75、86、89、120，同时保留 SM 120 的 PTX。若 `cuobjdump` 未加入 `PATH`，可在 `seal` 或 `audit` 后附加 `--cuobjdump` 和该程序的绝对路径。

## 复核与更新边界

对已验收的解包目录，设置 `ENGINE_DIR` 指向包含 `bin`、`lib`、`ct-nav-v2` 等子目录的 `engine`，然后在上面的 Bash 环境中运行以下命令。它逐件核对 62 个文件，重新检查 CUDA 和实际链接，在内存中重建归档并与锁定的 SHA-256 比较。

```bash
"${release[@]}" audit --engine "$ENGINE_DIR"
```

桌面包复用现有引擎前，需通过 [112 个编译输入](../packaging/compiled.lock.json)及[依赖归档](../packaging/dependencies.lock.json)的核验。任一已锁定编译输入改变时，桌面打包将拒绝沿用旧引擎。

`seal` 只生成候选归档、`engine.candidate.json` 和 `compiled.candidate.json`，保留仓库中的原锁文件。新候选需单独核验源码范围、几何与计分回归、CPU/GPU 对照及目标设备兼容性，再成套审核归档和三份锁文件。架构或编译单元数量变化时，还需复核程序配置、显卡探针和覆盖记录。编译、链接及归档一致性检查不能替代剂量验证。
