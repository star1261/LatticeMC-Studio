# 旧版 Geant4 和 Celeritas 环境维护

首次从公开源码构建请使用仓库根目录下 `docs/native-build.md` 中的构建入口，可生成两套 CT 导航库。本文记录旧版基础库的重建流程。

**已有安装，直接按[导航库的只读复核步骤](导航库.md)检查全部运行库。** Studio 0.15 启动会检查专用 CT 导航库，即便选择 CPU 或水箱也需要安装完整。下文的 `prepare.py` 仅处理沿用自 0.11 的基础库。

仅在重建冻结的历史安装时阅读[导航重建所需的固定输入](导航库.md)。基础库可从原版源码生成。导航库另需指定的 Ninja 记录、目标文件和 v1 几何夹具。仅安装相同版本的 Geant4 和 Celeritas 无法保证这些摘要相同。

在 `G4-Ubuntu` 的 Bash 终端里进入包含 `run.sh` 和 `support` 的 Studio 根目录。所有命令都从这个目录运行。工具无需旧版 LatticeGPU 项目源码目录、病例或网络连接。

## 已经装好的电脑

先加载本机受信任的 WSL 环境配置，再执行复核。

```bash
source "$HOME/.config/latticegpu/0.3.sh"
export G4LAB Geant4_DIR CELERPREFIX
python3 -B -S -X utf8 support/prepare.py verify
```

显示“检查通过”说明 Studio 可以找到两组修正库、独立 CT 几何库和能谱表，库的摘要及动态链接顺序符合安装记录。这个命令不要求保留原版源码，只读取环境和文件，跳过显卡查询。要核对更多来源，可在保有源码和编译目录的机器上运行 `python3 -B -S -X utf8 support/prepare.py audit`。

## 首次安装的前提

本工具面向 x86-64 Ubuntu 或 WSL，使用本机已经装好的软件。编译产物放在 WSL 的 Linux 文件系统内。不要把其他电脑的编译缓存或二进制文件搬过来。请使用可写的个人项目根目录，避免链接、空格和特殊字符。

| 依赖 | 准备内容 |
|---|---|
| Geant4 | 11.4.3，开启多线程、GDML，安装对应数据集。独立几何脚本按 `$G4LAB/install/geant4/lib` 定位共享库，含内置 CLHEP 和 `libG4ptl.so.3.0.0`。`Geant4_DIR` 对应其中的 `cmake/Geant4`。 |
| Celeritas | 标准版 0.7.1 的头文件、共享库与 CMake 配置，使用同一 Geant4、CUDA 和编译器。启用 CUDA、Geant4、OpenMP，选 ORANGE、双精度、CGS、XORWOW 和按轨迹槽重设种子。 |
| Celeritas 源码 | 保留换行的原版 v0.7.1 发布归档。参考归档的 `cmake/CgvFindVersion.cmake` 内嵌标签 `v0.7.1` 和短标识 `4800ad152a`。开发分支、缺失归档版本信息的副本及已打补丁的源码均无法通过校验。 |
| 编译工具 | Python 3.9 以上、CMake 3.24 以上、Ninja、GCC、GNU 链接器、`ldd`、CUDA Toolkit 12.4 以上，含 NVCC、CUB、Thrust 和静态运行库。实际显卡架构必须在 NVCC 支持范围内。 |
| 其他依赖 | Celeritas 使用的本机 `nlohmann_json` 开发包及其 CMake 配置。默认读取 `CeleritasConfig.cmake` 中记录的目录。必要时导出 `nlohmann_json_DIR` 指向含 `nlohmann_jsonConfig.cmake` 的目录。 |

参考安装使用 GCC 13.3.0、GNU ld 2.42、Ninja 1.11.1、CMake 3.28.3、CUDA 12.9.86、架构 120、CUB 和 Thrust 2.8.2.0、OpenMP 4.5、nlohmann_json 3.11.3。最低版本检查只筛查明显不兼容的环境，其他组合仍需实机验证。特别是独立重链步骤需要生成与本机基线逐字节一致的共享库。

### 环境配置

Windows 启动的 `run.sh` 会加载 WSL 当前用户的 `~/.config/latticegpu/0.3.sh`。如果配置已经存在，先核对内容，保留原文件。首次配置可以参考以下片段，把根目录和 CUDA 路径改为自己的实际位置。使用 `source` 前确认脚本内容可信。

```bash
export G4LAB="$HOME/g4lab"
export Geant4_DIR="$G4LAB/install/geant4/lib/cmake/Geant4"
export CELERPREFIX="$G4LAB/install/celeritas"
export CUDA_HOME=/usr/local/cuda
source "$G4LAB/install/geant4/bin/geant4.sh"
export PATH="$CUDA_HOME/bin:$G4LAB/install/geant4/bin:$CELERPREFIX/bin:$PATH"
export LD_LIBRARY_PATH="$G4LAB/install/geant4/lib:$CELERPREFIX/lib:$CUDA_HOME/lib64${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
export LATTICE_ARCH=native
export LATTICE_JOBS=2
```

如果使用具体架构号，请在同一个配置里将 `LATTICE_ARCH` 改成显卡对应的数字。`120` 只代表参考机的配置。预检不要求可用显卡，`native` 在实际编译时依赖本机架构探测。数据集独立安装时，按 `geant4-config --datasets` 的清单配置对应环境变量。

### 新建两组物理库和一套 CT 几何库

```bash
(
  set -e
  source "$HOME/.config/latticegpu/0.3.sh"
  export G4LAB Geant4_DIR CELERPREFIX
  unset PYTHONPATH PYTHONHOME LD_AUDIT LD_PRELOAD
  CS="$G4LAB/src/celeritas-0.7.1"
  python3 -B -S -X utf8 support/prepare.py preflight --source "$CS"
  python3 -B -S -X utf8 support/prepare.py physics   --source "$CS"
  python3 -B -S -X utf8 support/prepare.py orange    --source "$CS"
  python3 -B -S -X utf8 support/prepare.py verify
)
```

`CS` 指向含 `CMakeLists.txt` 的原版源码根目录。源码位于其他位置时只需改这一行。各步骤说明如下。

1. `preflight` 只读检查工具、Geant4 数据目录、Celeritas 头文件、重链依赖和原版源码。在内存中应用补丁，核对改动前后的摘要，并显示目标目录是否存在。预检不执行 CMake 配置。
2. `physics` 新建 `$G4LAB/install/lattice-03`。先复制已核对的编译输入并应用两项物理修正，在副本中用 CMake 和 Ninja 构建 `accel`。将五个共享库和摘要保存为 `combined`。接着仅为能损样条改变一份源码，增量构建后保存 `loss-spline` 及变更记录，再恢复编译副本的原有文件。两组库之间只允许 `libceleritas.so` 有差别。整个过程不调用全局安装命令。
3. `orange` 使用现有目标文件和 [独立几何脚本](../rect/build_isolated.py) 重链基线。基线必须与 `combined/liborange.so` 逐字节一致。随后只重编 `UniverseInserter.cc`，对 50³ 和 100³ 合成网格做主机端几何检查，并将独立库和记录放入 `$G4LAB/install/lattice-ct-orange`。构建目录默认为 `$G4LAB/build/ct-orange/v1`。
4. `verify` 仅复核基础库。完成后按[导航库说明](导航库.md)准备 0.15 的 CT 导航库，随后再检查显卡及编译 Studio 本体。

各命令均不执行粒子输运。请保留 `lattice-03/tree`、`lattice-03/build` 和独立几何构建目录，以便复核或重建。只有 `combined` 和 `loss-spline` 的共享库无法单独重建几何库。

### 失败时先检查什么

- 物理库已完成、几何库尚未安装时，可跳过 `physics`，直接执行 `orange`。如果只留有失败的几何构建目录，可在 `orange` 和后续 `audit` 中同时指定新的 `--tag v2`。
- 新建步骤拒绝覆盖已有安装。遇到中断，先查 `lattice-03` 内的 `configure.log`、`combined-build.log` 或 `loss-spline-build.log`。保留旧目录，查明原因再使用独立的新环境。
- 配置头不一致时，核对标准版 Celeritas 和构建副本使用的编译器、CUDA、OpenMP、Geant4 和精度选项。重链失败时，核对 `CMakeCache.txt`、`build.ninja`、链接器、库路径和 Release 选项。不要手工篡改摘要。
- `verify` 成功但 `audit` 失败时，检查是否保留了同次构建的源码、目标文件、独立几何构建目录和标签。`audit` 核对目标文件名称、存在性及非空状态，复核已保存的重链接基线摘要。它不会重新链接或重做几何测试。

## 补丁和核验范围

| 文件 | 作用 |
|---|---|
| `GeantImporter.cc` | 保持原版，核对元素排序所依赖的导入代码。 |
| `GeantMicroXsCalculator.cc` | 按全局元素序号排列局部元素副本，使微观截面表和材料组分配对。 |
| `MaterialParams.cc` | 先将质量辐射系数换算到原子截面，再按原子比例与数密度计算混合物辐射长度。 |
| `GeantProcessImporter.cc` | 仅在 `loss-spline` 中为电子和正电子受限阻止本领表及其派生射程选择三次样条。 |
| `UniverseInserter.cc` | 仅在独立几何构建中补齐矩形网格中间层的空编号，使叶子体积对应物质。 |

[patches.py](patches.py) 和 [prepare.py](prepare.py) 整理自 LatticeGPU 0.3 至 0.9 的自有脚本，仅保留 Studio 所需的改动。核对了每个版本的以下四个原文件，同名文件在七个版本中的 SHA-256 一致。

| 原脚本 | SHA-256 |
|---|---|
| `tools/build_variants.py` | `8cab25a3e3fc52e822ca187666dca7b2b471942f104022edf186acbc1ef03714` |
| `tools/element_experiment.py` | `401a73370475c42383b34d692fdde92845545e0c27b4097a644a9c7181f96d7c` |
| `tools/material_experiment.py` | `bbf8f2ecc8c8441a646d940929b03451002987c8de604fbe1274f0a3c39c0135` |
| `tools/photon_control.py` | `5fdf3dd6373f58a84264dfa9a554e0d9d0ef28bbcad9dd0432c980e57c087637` |

源码校验覆盖归档中的 `CMakeLists.txt`、`COPYRIGHT` 和 `src`、`cmake`、`external` 下共 1,873 份文件。按 Python 的相对 `Path` 排序，依次写入相对路径的 UTF-8 字节、零字节和文件 SHA-256 原始字节，整体再取 SHA-256。参考摘要在 `prepare.py` 的 `INPUT_HASH` 中，覆盖编译输入，不能当作整个发行压缩包的摘要。

在本机保留的环境中，`preflight`、`verify` 和 `audit` 均通过。三项物理变换的输出与旧脚本逐字节一致，独立几何改动与现有源码副本一致。检查了两组各五个共享库、86 个 ORANGE 目标文件的存在情况及保存的基线摘要。运行 `python3 -B -S -X utf8 support/test_prepare.py -v` 可用合成字节检查两次构建的流程、异常和防覆盖行为。该测试在 `support` 下临时创建小目录，模拟编译命令，结束后自动清理。新脚本尚未在空白安装上执行全量编译。上述检查不评价剂量准确性、性能或临床适用性。

This product includes software developed by Members of the Geant4 Collaboration ( http://cern.ch/geant4 ).

请保留 [Geant4 许可](../../licenses/Geant4.txt)、[Celeritas 声明](../../licenses/Celeritas.txt)、[MIT 许可](../../licenses/MIT-Celeritas.txt) 及原源码中的版权与许可标注。其他来源参见 [NOTICE](../../NOTICE.md)。
