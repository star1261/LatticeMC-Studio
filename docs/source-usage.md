# LatticeMC Studio · 运行目录说明

本文对应执行 `studio.py prepare` 后生成的 `out\source\Studio`。在源码仓库中阅读时，请先按根目录 `README.md` 的快速上手准备环境。运行目录内有 `anatomy.py`、`server.py` 和 `tests`，仓库根目录则有 `studio.py`、`backend` 和 `frontend`。

> 本项目用于学习与科研，尚未完成设备标定和临床验证，不能用于患者治疗决策。

[合成 CT 示例](合成影像测试.md) · [使用与方法文档](README.md) · [第三方声明](../NOTICE.md)

## 工作流程

| 环节 | 能做什么 |
| --- | --- |
| 影像与结构 | 扫描 DICOM 文件夹，检查 CT、RTSTRUCT、RTPLAN 和 RTDOSE 的引用关系。仅有 CT 时可浏览三视图。 |
| 晶格与射束 | 导入或生成球心，逐球调整、锁定、保存方案，筛选射束方向。既有计划的控制点回放与理想圆束模拟分开处理。 |
| 输运与计分 | 保留原生 CT 材料网格。剂量网格可独立设置或匹配原始分辨率。支持固定光子数、分区精度检查及批量实验。 |
| 剂量评价 | 查看原始体素、剂量剖面、等剂量线、DVH 和近邻球峰谷比，比较同一病例的结果并导出三维数据。 |

## 从生成目录启动

推荐在仓库根目录通过 `studio.py run` 运行。若要直接调试生成目录，以下示例适用于默认 `out` 路径，且已在仓库根目录按 `requirements.txt` 安装好 `.venv`。在含 `anatomy.py` 的生成目录中打开 PowerShell，执行以下命令。

```powershell
$py = (Resolve-Path ..\..\..\.venv\Scripts\python.exe).Path
$demo = Join-Path (Split-Path -Parent (Resolve-Path ..\..\..).Path) ("LatticeMC-Demo-" + [guid]::NewGuid().ToString("N"))
& $py -B -X utf8 .\tests\synthetic_ct.py --output "$demo" --prepare vnc
```

核对通过后可打开 `$demo\cases\ctvncdemo\preview.png`。要继续浏览合成影像，请在同一窗口执行下列命令。

```powershell
$env:LATTICE_DATA = $demo
& $py -s -B -X utf8 .\server.py
```

浏览器打开后请保留终端。直接执行 `server.py` 不会读取仓库的 `.studio-local.toml`，需要时请在当前窗口设置环境变量。工作台会检查计算环境，缺少运行库时仍可浏览。请勿将虚拟环境、患者资料、运行结果或修改后的代码放进生成目录。

## 计算与测试

需要计算时请先退出运行中的工作台。回到源码仓库根目录，按仓库内的 `docs/native-build.md` 运行 `studio.py bootstrap` 和 `studio.py smoke`。之后请使用 `studio.py run`，它会读取成功构建时选定的 WSL 发行版及运行库。直接执行 `server.py` 时，需要自行提供对应的 `LATTICE_WSL` 和 `LATTICE_RUNTIME`。

开发时修改仓库内维护的代码。回到仓库根目录后，用 `& $py -B .\studio.py test` 运行结构、业务和前端回归。可选浏览器回归需额外安装 `requirements-test.txt` 中的测试依赖并设置 `LATTICE_TEST_BROWSER`。开发工具和历史归档的配置见仓库的 `docs/development.md`。合成示例仅用于软件验证。

## 数据与许可

反馈问题请使用合成数据，勿提交病例、医院资料、计算结果、会话链接或日志。

原创部分适用[学习与非商业科研许可](../LICENSE)。非商业学习、教学和科研免费，商用须事先取得著作权人的书面授权。第三方来源见[致谢](../NOTICE.md)。
