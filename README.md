# LatticeMC Studio

**晶格放疗蒙特卡罗科研工作台** · 0.15.0 RC3 · Windows x64

LatticeMC Studio 是一套面向晶格放疗（LRT）的 GPU 蒙特卡罗剂量研究工作台。研究者可以在 CT 上布球、调整射束方向，并沿相邻球心的连线比较两侧剂量峰、球面间的最低剂量和峰谷剂量比（PVDR）。工作台也支持回放已有放疗计划、叠加参考剂量和比较剂量体积直方图（DVH）。

> 本项目用于学习与科研，尚未完成设备标定和临床验证，不能用于患者治疗决策。

[合成 CT 示例](docs/合成影像测试.md) · [功能与方法](docs/README.md) · [计算引擎](docs/native-build.md) · [开发与测试](docs/development.md) · [使用许可](LICENSE) · [第三方致谢](NOTICE.md)

## 面向晶格放疗的改进

[Geant4 11.4.3](https://geant4.web.cern.ch/download/11.4.3.html) 提供电磁物理模型和多线程 CPU 参考计算。[Celeritas 0.7.1](https://github.com/celeritas-project/celeritas/releases/tag/v0.7.1) 提供 GPU 粒子输运框架和 ORANGE 几何导航。LatticeMC 针对 CT 体素网格改进了粒子追踪和剂量计分，并逐对评估相邻晶格球的峰谷剂量及统计不确定度。

| 研究环节 | LatticeMC 的实现 |
| --- | --- |
| CT 建模与材料 | [直接解析体素材料数组](engine/src/ct_input/)，保留 CT 原始分辨率。导入物理表时[对齐元素与微观截面的顺序](engine/support/patches.py)，按原子分数和原子质量计算混合材料的辐射长度。 |
| 光子追踪 | 综合加速模式[按光子能量选择路径](engine/src/HybridFlight.hh)。从 0.15 MeV 起使用 Woodcock 追踪，更低能量的光子可连续跨过同材料体素。对材料变化频繁且[符合网格条件](engine/src/OpticalPolicy.hh)的 CT，低能光子还可跨材料[逐段累积光学厚度](engine/src/OpticalIntegral.cuh)。 |
| GPU 调度 | 按飞行路径整理[光子轨迹索引](engine/src/GroupedFlight.cuh)，按边界、停止、散射等状态对[电子和正电子分组](engine/src/charged_lanes.cu)，减少同组线程互相等待。调度保留各粒子的随机状态。 |
| 剂量与峰谷统计 | [剂量网格](docs/单网格计分与保存.md)可跟随 CT 或独立设置。局部计分仍保留全 CT 输运。分开统计几何中点与剖面最低点。启用[联合精度检查](docs/在线分区精度.md)后，即使靶区均值已稳定，只要谷值或 PVDR 的不确定度仍超标，就不会提前停止。 |
| 晶格方案比较 | 对[理想圆束](docs/晶格理想圆束优化.md)，按球心和射束方向保存剂量分量。调整权重时可复用这些分量筛选候选方案，再用独立随机种子完整复算入围方案。 |

GPU 调度设计参考了 [gDPM 2.0 的粒子分类输运](https://arxiv.org/pdf/1107.3355)和 [GPUMCD 的粒子池研究](https://arxiv.org/pdf/1101.1245)。

<details>
<summary>合成 CT 实测 · 建模耗时与整程耗时分别怎样比较</summary>

两项测试均使用 33 个晶格球，计时范围和对照对象不同。

- **首次 CT 几何建模**　将 Celeritas 原版 SharedParams 入口与 LatticeMC 的体素数组读取入口进行对照。单 CPU 线程下，每种网格交替运行三对，取建模耗时中位数。153 × 153 × 113 网格从 3.332 秒降至 2.471 秒（减少 25.86%），255 × 255 × 113 网格从 8.656 秒降至 6.130 秒（减少 29.18%）。
- **从提交到报告可读**　对比 LatticeMC 在跨材料输运、能损采样和主机调度优化前后的两个版本。在 RTX 5060 Ti 8 GB 上使用同一套高异质合成 CT、6 MV 参考能谱和相同的 100,900,800 个入射光子。耗时从 195.653 秒降至 151.043 秒（减少 **22.80%**），最终三维剂量文件逐字节相同。

另一组细网格短任务的总耗时增加了 3.98%。这些测量只反映上述测试条件下的性能，不能外推到其他显卡或患者病例，也不能作为临床剂量准确性的依据。

</details>

## 下载后能做什么

| 目标 | 所需环境 |
| --- | --- |
| 生成合成 CT、导入轮廓和球心、检查预览图 | Windows PowerShell、64 位 Python 3.14 及四个 Python 依赖。无需 GPU、WSL 或患者文件 |
| 打开源码工作台、浏览影像和准备方案 | 同上，加 Edge 或 Chrome。图形文件选择需要 Python 的 Tk 组件 |
| 运行粒子输运 | 另需 WSL 2、Geant4、Celeritas、CUDA、物理数据和项目专用 CT 导航库。详见[计算条件](#运行模拟前) |

仓库提供源代码、合成数据生成器和两份公开参考能谱。安装程序、已编译的计算引擎、运行库、物理数据压缩包和真实病例均未随附。

## 快速上手

在仓库根目录打开新的 PowerShell 窗口。以下步骤使用同一个窗口，不需要激活虚拟环境。首次安装依赖需要联网。

### 1. 准备环境

```powershell
python -m venv .venv
$py = (Resolve-Path .\.venv\Scripts\python.exe).Path
& $py -m pip install -r .\requirements.txt
& $py -B .\studio.py prepare
```

看到 `out\source\Studio` 时，说明源码已整理到运行目录。下面使用默认的 `out` 路径。若自行设置过 `LATTICEMC_OUT`，请使用该命令实际输出的路径。

### 2. 用数学图形生成一个七球示例

```powershell
$studio = (Resolve-Path .\out\source\Studio).Path
$demo = Join-Path (Split-Path -Parent $PWD.Path) ("LatticeMC-Demo-" + [guid]::NewGuid().ToString("N"))
& $py -B -X utf8 "$studio\tests\synthetic_ct.py" --output "$demo" --prepare vnc
```

脚本会在仓库旁新建一个独立目录。看到“核对通过”和“7 个球心”后，打开 `$demo\cases\ctvncdemo\preview.png`。中间一层能看到五个球，另两个球位于该层上下各 30 mm。详细坐标与预期体积见[示例核对说明](docs/合成影像测试.md)。

### 3. 打开工作台

```powershell
$env:LATTICE_DATA = $demo
& $py -B .\studio.py run
```

浏览器将打开本机工作台。保留 PowerShell 窗口，结束时用工作台右上角的退出按钮。若浏览器没有自动打开，请使用终端显示的本机地址。该链接只供当前会话使用，请勿分享。

启动时会检查计算环境。若没有配置引擎，仍可浏览示例，计算功能暂不可用。需要自行打开浏览器时可以使用 `studio.py run --no-browser`。准备好 Python 依赖后也可以双击根目录的 `start.cmd`。只有源码时它会打开浏览器工作台，已有桌面构建时沿用桌面版。需要指定示例数据时请在设置了 `LATTICE_DATA` 的同一个终端中启动。

## 科研工作流

| 环节 | 功能 |
| --- | --- |
| [影像与结构](docs/多轮廓与计分.md) | 扫描 DICOM 文件夹，核对 CT、RTSTRUCT、RTPLAN 和 RTDOSE 的引用关系。仅有 CT 可以浏览联动三视图 |
| [布球与射束](docs/布球与射束.md) | 多靶区布球，导入、自动生成、手动调整和锁定球心，保存多个方案并[筛选方向](docs/晶格方向筛选.md) |
| [计划回放](docs/医院计划与剂量.md) | 检查已有计划的控制点、动态 MLC 和配套剂量。区分医院 RTDOSE、研究模型输出与理想圆束计算 |
| [输运与计分](docs/计算方法.md) | 保持原始 CT 材料分辨率，单独设置[剂量网格](docs/独立剂量网格.md)或与 CT 对齐，支持固定光子数与[分区精度](docs/在线分区精度.md)检查 |
| [评价与导出](docs/剂量评价.md) | 联动查看切片和三维剂量，比较剖面、DVH、峰谷比以及[同一病例的不同结果](docs/剂量对比与区域重算.md)，支持[批量实验与导出](docs/批量实验与三维导出.md) |

## 运行模拟前

源码可在 Windows x64 上通过 WSL 2 的 Ubuntu 24.04 编译计算引擎。需要可在 WSL 中使用的 NVIDIA 显卡和 Windows 驱动。CPU 参考计算也使用这套带 CUDA 的构建环境。只浏览工作台可以跳过本节。

完成上面的 Python 环境准备后，在仓库根目录运行以下命令。把 `Ubuntu-24.04` 换成第一条命令列出的实际名称。建议使用独立的 WSL 发行版。第二条命令以该发行版的 root 身份安装编译工具、NVIDIA 软件源和 CUDA 12.9 开发库，并从公开源码构建。请先审阅[构建脚本](tools/native/bootstrap.py)和[依赖校验清单](tools/native/upstream.json)。

```powershell
wsl.exe --list --verbose
& $py -B .\studio.py bootstrap --wsl Ubuntu-24.04 --install-deps
& $py -B .\studio.py smoke
& $py -B .\studio.py run
```

逐条运行。命令失败时先查看错误和日志。首次构建会下载并校验 Geant4、Celeritas 和 12 份公开物理数据，按本机显卡编译普通和多密度 CT 导航库。已有可用环境时直接运行最后一条即可。若先打开过工作台，请先退出，避免占用同一构建目录。

`smoke` 使用七球水箱和多密度合成 CT 分别跑 CPU 与 GPU，校验入射光子、能量、三维剂量及报告。每次都新建独立目录，结果位置会打印在终端。这是功能测试，不能据此评定剂量学精度。详见[构建、离线缓存与故障排除](docs/native-build.md)。

## 源码导航与测试

| 目录 | 主要内容 |
| --- | --- |
| [frontend](frontend/) · [backend](backend/) | 三视图、三维显示、本机服务、DICOM、方案、任务与剂量分析 |
| [engine](engine/) · [research](research/) | C++ / CUDA 输运、材料、导航、计分及科研分析 |
| [tests](tests/) · [tools](tools/) | 合成数据生成、回归用例、构建与核验工具 |
| [desktop](desktop/) · [installer](installer/) · [packaging](packaging/) | 可选的 Windows 桌面外壳、安装器源码与依赖清单。复现桌面包需要[额外的本地输入](docs/development.md#离线输入) |
| [resources](resources/) · [licenses](licenses/) | 公开参考能谱与第三方许可证 |

只修改上述维护目录中的源文件。`out\source\Studio` 由[源文件映射](packaging/source-map.json)生成，手工修改会使后续校验停止。结构检查需要 Git。完整回归另需 Node.js，第二条命令包含第一条的检查。浏览器交互测试还需安装 [requirements-test.txt](requirements-test.txt) 并配置浏览器路径，详见[可选测试](docs/development.md#浏览器与历史回归)。

```powershell
& $py -B .\studio.py test --repository-only
& $py -B .\studio.py test
```

## 数据与许可

请用合成数据反馈问题，勿提交病例、医院资料、计算结果、日志或会话链接。请将[本机配置模板](studio-local.example.toml)另存为 `.studio-local.toml`，仅在本机使用。

原创代码和文档适用[学习与非商业科研许可](LICENSE)。非商业学习、教学和科研免费，允许修改、免费分享和发表研究成果。商用须事先取得著作权人的书面授权，包括集成到商业 TPS、开发商业产品或提供收费计算服务。

申请商业授权时，请通过项目发布仓库联系维护者，说明使用方、版本、用途和范围。请勿附带患者或医院资料。第三方代码和参考能谱沿用[各自的许可](NOTICE.md)。
