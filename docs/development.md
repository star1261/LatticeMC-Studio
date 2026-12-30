# 开发、构建与回归

[返回项目首页](../README.md) · [原生引擎](native-build.md) · [参考方法](计算方法.md)

## 从源码开始

在仓库根目录按[快速上手](../README.md#快速上手)创建 Python 环境并生成运行目录。源码浏览和合成示例无需准备打包用的六个离线输入。

- 调试工作台时用 `python -B studio.py run`，可按需追加 `--no-browser`。若没有激活虚拟环境，请将 `python` 换成 `.venv` 中的解释器。
- 请把 `LATTICE_DATA` 和 `LATTICE_RUNTIME` 设到仓库之外。未配置数据路径时，源码工作台默认使用仓库上一级的 `LatticeMC-DevData`。多份源码在同一父目录时会共享这一默认位置，建议显式指定不同目录。
- `out/source/Studio` 内的 `README.md` 来自 `docs/source-usage.md`，相对链接由构建工具调整。仓库首页是独立维护的 `README.md`。

## 目录和调用关系

```text
Windows WinForms / WebView2                desktop/
      ↓ 本机受限会话
前端与联动视图                            frontend/
      ↓ 本机 API
Python 服务和任务管理                      backend/service/
      ├─ 影像、计划和布球                   cases/ plans/ beams/ radiotherapy/
      ├─ 计算、筛选和实验                   compute/ optimization/ experiments/
      ├─ 分区精度、剂量分析与结果             precision/ analysis/
      └─ 发行版的预编译引擎接入              runtime/
              ↓ WSL 2
C++ / CUDA / Geant4 / Celeritas            engine/
```

| 修改目标 | 首先查看 |
|---|---|
| CT 文件夹识别与结构引用关系 | [dicom_folder.py](../backend/cases/dicom_folder.py)、[import_case.py](../backend/cases/import_case.py) |
| 方案保存、球心和射束 | [plans](../backend/plans/)、[beams](../backend/beams/)、[layout](../frontend/layout/) |
| 医院计划、剂量读取与动态回放 | [radiotherapy](../backend/radiotherapy/)、[hospital](../frontend/hospital/) |
| 原始体素、DVH 和三维评价 | [analysis](../backend/analysis/)、[eval](../frontend/eval/)、[reports](../frontend/reports/) |
| 服务进程、子窗口、导出和关窗 | [Service.cs](../desktop/Service.cs)、[Desktop.cs](../desktop/Desktop.cs)、[Window.cs](../desktop/Window.cs) |
| 计算任务、材料、输运和打分 | [compute](../backend/compute/)、[src](../engine/src/)、[physics](../engine/physics/)、[rect](../engine/rect/) |

## 环境与路径

Windows 上使用经验证的 64 位 Python 3.14，安装 [requirements.txt](../requirements.txt) 中列出的依赖。图形导入需要 Tk。运行前端测试需要 Node.js，浏览器集成测试使用兼容的 Chromium 浏览器。工作台测试若缺少外部条件会报告跳过项目。构建桌面版额外需要本机 Git、.NET Framework 4.8 的 64 位 C# 编译器和下列离线组件。运行桌面界面需要 WebView2 Evergreen。开发机上的 WSL 与 GPU 要求见[引擎说明](native-build.md)。

可在仓库根目录创建被忽略的 `.studio-local.toml`。配置值支持相对仓库根目录的路径。环境变量优先，示例见 [本机配置模板](../studio-local.example.toml)。

| 本机设置 | 环境变量 | 用途 |
|---|---|---|
| out | LATTICEMC_OUT | 构建产物、临时目录与验收记录，缺省为仓库内被忽略的 out |
| dependencies | LATTICEMC_DEPS | 只读的离线依赖缓存 |
| wsl | LATTICE_WSL | WSL 发行版名称，首次使用见[从源码构建](native-build.md) |
| runtime | LATTICE_RUNTIME | 源码模式的 CT 导航库、计算缓存。原生编译将写入其 cache 子目录 |
| data | LATTICE_DATA | 源码模式的资料目录。建议选择不会影响正在运行任务的专用位置 |
| browser | LATTICE_TEST_BROWSER | 浏览器回归使用的可执行文件 |

`studio.py desktop` 沿用 Windows 版启动器的数据规则，可用 `--data` 指定另一份独立资料，或用 `--viewer` 跳过 WSL 计算。该命令打开上一次验证成功的预览。需要看到新的源码变更时先执行 `build` 和 `preview`。源码模式通过 `run` 打开原有浏览器工作台。双击仓库根目录的 `start.cmd` 会在没有桌面构建记录时启动源码模式。指定桌面参数或已有构建记录时，仍会执行完整的桌面检查。

## 离线输入

[依赖清单](../packaging/dependencies.lock.json)列出六个文件的精确名称、长度和 SHA-256。缺省目录为仓库上一级下的 `Dependencies/LatticeMC/0.15.0-rc3`。可将整套已验证的依赖缓存复制到另一台开发机，并设置 dependencies。独立运行源码的 `prepare`、`test` 无需 Windows 发行依赖缓存。

- `python-win64.zip` 是已经筛选并验证过的 Windows Python 运行库及相关许可文件，不含工作台代码、会话或数据。打包时重新生成程序文件校验表。
- `engine.tar.gz` 包含已编译的多架构计算程序及必要库。只有 [编译输入清单](../packaging/compiled.lock.json)与[引擎清单](../packaging/engine.lock.json)均匹配时可复用。
- `LatticeMC-Physics-Geant4-11.4.3.zip` 提供公开物理资源。病例、医院实测数据和研究结果不属于物理资源包。
- `microsoft.web.webview2.1.0.4443.33.nupkg` 与 `MicrosoftEdgeWebview2Setup.exe` 分别提供桌面 SDK 和缺失运行时时的安装引导程序。开发构建本身不联网。
- `Geant4-11.4.3-CLHEP-source.zip` 是公开的配套源码。准备干净的 Geant4 11.4.3 原始源代码树（保留 LF），运行 `python -B -m tools.license_sources <Geant4源码根目录> <已存在的依赖目录>`。只有生成结果与锁定摘要完全一致才写出，且不覆盖现有文件。重建、修改和重新组合见 [CLHEP 说明](../packaging/desktop/notices/licenses/CLHEP.md)。

仓库不携带这六个归档或二进制输入。仅凭仓库无法构建相同的 Windows 发行包。原生库更新时请一并复核 [源码致谢](../NOTICE.md)和[桌面包清单](../packaging/desktop/notices/THIRD_PARTY.md)、对应源码和适用条款，并更新 `packaging/notices.lock.json`。构建会检查许可摘要、说明、离线源码与关联组件，在缺失或被意外替换时停止。

## 修改源码与运行测试

1. 在对应功能目录编辑源文件。新模块登记到 [source-map.json](../packaging/source-map.json)。键是兼容目录中的文件名，值是此仓库中的维护路径。Python 保持原来的导入名，避免改变 WSL 脚本、测试工具和历史记录的查找方式。
2. 运行 `python -B studio.py prepare`。生成目录按清单逐一核对，遇到未知文件或手工修改会停下并提示。不要在生成目录中建虚拟环境，直接执行单个模块时加 `-B`。需要更换目录结构时优先选择新的独立输出目录。
3. `python -B studio.py test` 会运行结构、安装器和 WSL 接口测试，然后检查原业务、浏览器和前端脚本。加 `--repository-only` 可只跑前一组。加 `--history 路径` 可为两项只读复核提供外部汇总记录。缺少归档时这两项保留明确的跳过提示。

## 浏览器与历史回归

默认测试不需要患者资料。要覆盖 CT 联动、计划回放和报告交互，在仓库根目录用下面的命令启用无界面浏览器测试。请将最后的浏览器路径改为本机已安装的 Chrome 或 Edge。`websocket-client` 只供测试驱动使用，工作台本身不依赖它。

```powershell
$py = (Resolve-Path .\.venv\Scripts\python.exe).Path
& $py -m pip install -r .\requirements-test.txt
$env:LATTICE_TEST_BROWSER = Join-Path $env:ProgramFiles "Google\Chrome\Application\chrome.exe"
& $py -B .\studio.py test
```

缺少浏览器设置时，依赖浏览器的检查会跳过。提供了路径但缺少测试库时，相关测试会报错。若只需运行日常回归，可在新 PowerShell 窗口中不设置该变量。测试记录位于构建目录的 `verify` 子目录。

两项历史复核需要另行保存的汇总记录。仓库中的 `tests/gpu_transport/receipts.json` 仅存放摘要。`tests/archive_flights.py` 是针对外部合成实验环境的独立工具，依赖其专用脚本和基准文件，不在日常测试命令中运行。

## 可选的桌面构建

1. 面向用户发布的应用文件登记到 [desktop-files.json](../packaging/desktop-files.json)。在旧版里靠发布脚本动态替换的 16 个程序文件，现在由 [三组局部差异](../packaging/desktop/)明确描述。它们分别处理计算可用性、打包环境和临床模板，补丁冲突会终止构建。发行版移除合成案例入口，保留空白模板。这些差异不会改写开发目录。调整组件数量时同步复核桌面和安装器清单门槛。
2. `python -B studio.py build` 离线构建程序和安装包。配置、源码、依赖校验表没有变化时复用已核验的结果。需要强制重建时使用 `--rebuild`。涉及原生算法的改动应按[多架构说明](native-build.md)先验证新引擎。
3. `python -B studio.py verify --full --ui` 运行完整的隔离试装与基础交互回归。安装测试使用临时用户注册项和临时快捷方式目录，测试后清理，不改动真实应用入口。提供 `--fixture 外部合成剂量目录` 可扩展报告与三维导出测试。仅使用经过验证的合成测试记录。加 `--startup` 可用空白临时目录验证浏览、CPU 降级和自动设备选择，要求已有可用 WSL 环境，期间不启动粒子输运。

## 输出目录

| 目录 | 内容 |
|---|---|
| source/Studio | 与原有脚本兼容的生成目录，可按需重新生成 |
| obj、packages、installer、tmp | 编译、校验和中间产物 |
| dist | Windows 单文件安装程序、安装说明和校验表 |
| preview | 按安装包摘要分开的本机预览，保留先前打开的版本 |
| verify、desktop-qa | 测试结果和合成影像检查记录，留在本机 |

用户运行后产生的病例、计划与结果属于外部资料。生成的 dist 是待人工审核的本地候选，不包含源码仓库、测试夹具、运行日志或旧版病例。
