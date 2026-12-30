# Studio CT 专用盒体导航

本实验针对居中的 600 mm 世界盒、300 mm 体模、50³ 或 100³ 规则网格。保留原来五种材料、每格边界和 `[x,y,z]` 中 z 连续的存储顺序。只在几何文件有明确标记且结构匹配时启用。

## 已验证的范围

在 G4-Ubuntu 的 Geant4 11.4.3 和 Celeritas 0.7.1 上测试。合成材料公式为 `(2*x + 3*y + z + x//4 + y*z//13) % 5`。

| 主机几何检查 | 50³ | 100³ |
| --- | ---: | ---: |
| 同一程序内未标记旧版正对棱角的射线 | 0/32 | 0/32 |
| 新导航正对棱角的射线 | 32/32 | 32/32 |
| 新导航普通及靠近边缘的射线 | 136/136 | 136/136 |
| 从内部网格交点出发的方向 | 26/26 | 26/26 |
| G4Navigator 对照的步数 | 12,634 | 25,010 |
| G4Navigator 对照的体素访问次数 | 12,296 | 24,672 |
| 外部空气安全距离与 G4Box 最大差，mm | 2.14 × 10⁻¹⁴ 以内 | 2.85 × 10⁻¹⁴ 以内 |

`reference.py` 使用实际 `WaterPhantom(true)`、`G4Navigator` 与 Celeritas 的 `CoreGeoTrackView` 和 `LinearPropagator` 逐步比对。388 条射线的体积、体素编号、材料和越界均匹配，未见 Geant4 零步，最大步距差小于 2.30 × 10⁻¹³ mm。另核对每个体素中心、所有轴向穿越、额外 192 条斜射线，以及边界转向、反射、次级粒子、步长上限、横向位移和体积实例路径。

独立 CUDA 探针按 CUDA 12.9 和 sm_120 编译了实际的轨迹初始化、直线传播、边界动作、Urban 多重散射限步和散射执行器。探针没有启动入口。以上结果只证明合成几何的主机行为和设备编译兼容性。GPU 输运、粒子误差率与剂量结果需另行核对。

## 实现

`overlay.py` 从固定摘要的上游文件生成独立 `orange/OrangeTrackView.hh`，在原类内委托给 `StudioCtNav.i.hh`。保持已有参数、状态和 ABI 布局。入口包括初始化、距离查询、移到边界、越界、转向以及体积实例路径。保留当前步所在材料直到 `cross_boundary()`，之后由上游 `BoundaryExecutor` 通过新叶子的 `ImplVolumeId` 更新材料。

- 根单元 `[EXTERIOR]` 的原标志位保留，专用写入器额外设置 `0x5a10`。0.7.1 只使用低四位。新代码同时检查根单元、叶子数、网格尺寸及深度。未标记的 v1 仍使用原生逻辑。
- 外壳按有限盒体求射线入口和出口，排除擦过。若坐标按 cm 表示，设 `m=max(|x|,|y|,|z|)`，外部空气标量距离为 `min(m−15,30−m)` 再截到查询上限，和 Geant4 的无方向盒体下界一致。内格取最近格面距离。这个标量在盒角可低于欧氏距离。
- 同时到达多张格面时记录一个代表面供 ORANGE 识别，在越界时按最终方向重新判定三轴及叶子。负向选低侧，正向和内部切向选高侧。仅在浮点舍入量级校正共点，不人为向前推一小步。保留同材料间的边界。
- 限于此几何与无场直线传播。代表面法向不等于多面合成法向，未验证光学表面、旋转网格或磁场。上游全局 `supports_safety` 对含矩形阵列的几何仍为假，未屏蔽启动警告。

## 独立复核

在 WSL 的 Studio 根目录执行。要求原有 `rect` 文件、`rect/lab` 中的比较代码、G4-Ubuntu 公共安装及原始 v1 合成夹具。所有临时文件位于 C 盘工作区的 `../tmp` 下。`--record` 保留单份 JSON 结果。

```bash
export G4LAB=/opt/g4lab
python3 -B -m unittest rect.nav.test_overlay -v
python3 -B -u -m rect.nav.check --cuda-compile --record
python3 -B -u -m rect.nav.reference --record
```

## 构建独立库

`build.py` 读取原 Ninja 记录和对象，不执行旧构建系统。先重链原目标，逐字节核对五个 loss-spline 库和 v1 的 ORANGE 材料映射补丁。检查全部 557 个目标的依赖闭包，替换所有涉及该内联头的 140 个编译单元，其中 64 个为 CUDA。逐个检查编译器依赖文件确实选中了新头。

`GeantProcessImporter.cc` 的当前源码已和 loss-spline 构建时不同。该目标与几何头无关，使用已核对过的原 loss-spline 目标文件。新 `liborange.so` 使用已验证的 v1 `UniverseInserter.cc.o`。五个私有库全部重新链接，按 `$ORIGIN` 解析相互依赖。构建目录记录输入、命令、摘要与结果。

```bash
python3 -B -u -m rect.nav.build prepare --out ct-nav-v1
python3 -B -u -m rect.nav.build build --out ct-nav-v1 --jobs 2
python3 -B -u -m rect.nav.build verify --out ct-nav-v1
```

`prepare` 选做，检验重链和两个真实主机入口。`build` 可用相同命令续编，通过后自动执行 `verify`。并发数可设为 1 至 3。`--out` 可用 `../tmp` 下的绝对路径或相对该目录的名称。更换构建输入时使用新目录。确认 `verified.json` 的 `manifest` 等于 `lib/fingerprint.json` 的 SHA-256 后再使用。

## 新应用接入

1. 在新的应用构建目录中，给原 CMake 配置增加以下两个参数。钩子只对 `LatticeGPUStudio` 的 `lattice_gpu` 目标生效，保留原链接目标与 RUNPATH。

```bash
-DCMAKE_PROJECT_INCLUDE="$PWD/rect/nav/StudioCt.cmake" \
-DSTUDIO_CT_ROOT="$(realpath ../tmp/ct-nav-v1)"
```

2. 对新增的 CT GPU 分支单独生成 `phantom.json`。输入沿用字节标签和格数，调用 `from rect.nav.overlay import geometry_bytes`，将 `geometry_bytes(labels,n)` 用 `open("xb")` 写入新实验目录。CPU 参考保持原来的 `ct-material.u8`。
3. CMake 钩子定义 `STUDIO_CT_NAV=1`。在主机源码中按此宏包含 `Guard.hh`。仅在新版 CT GPU 分支初始化前调用 `studio_ct_nav::require_libraries()`，在取得核心参数后调用 `studio_ct_nav::validate_geometry(*core.geometry())`。同时保留原有的逐格材料表核对。动态符号查询允许同一应用在 CPU 或 v1 分支继续加载旧库，不得对这些分支调用新检查。
4. 仅在新版 CT GPU 的子进程把 `$STUDIO_CT_ROOT/lib` 放到 `LD_LIBRARY_PATH` 最前面。保留原有依赖路径。可执行 `python3 -B -u -m rect.nav.build verify --out ct-nav-v1 --exe /absolute/path/to/lattice_gpu`，校验五库的实际解析路径及合成几何。旧版 CPU、普通水箱及未标记几何继续使用原来的库路径。

不能仅替换一个共享库。初始化、次级轨迹、边界、普通传播与散射均含内联几何代码，应用的 `charged_lanes.cu` 等文件也会自行实例化它。重新配置新构建目录可防止混用旧目标文件。

## 通用网格分支与 ct-nav-v2（原生 CT 网格）

旧 `ct-nav-v1` 与 50³/100³ 的历史证据原样保留；原生 CT 与旧版 1 毫米网格使用 `Current\LatticeGPURuntime\ct-nav-v2`（ABI `0x5a100002`）。同一份 `StudioCtNav`/`Guard` 按几何标志自动分派：

- 根体积无 `GENERIC` 位（`0x5a15`）：保持原 50³/100³ 立方分支和原算术逐位不变；`ct_navigator=studio-rect-1 ct_abi=5a100001`。
- 根体积带 `GENERIC` 位（`0x5b15`）：按 `RectArrayRecord` 各轴 `dims` 与 `grid` 边界读取实际三轴半宽/边界；格内索引仍为 `[x][y][z]`、z 最快；surface id 按各轴 ragged 偏移编码；`ct_navigator=studio-rect-2 ct_abi=5a100002`。
- 世界/体模半宽来自写入器的实际 `x/y/z` 网格边界：原点在网格几何中心，三轴可以不同；`Guard::validate_geometry` 同时校验旧/新两种布局，`Guard::is_generic` 供 `geometry_check.cc` 选择日志。
- `ct-nav-v2` 的 `verified.json` 除旧 50³/100³ 记录（`geometry`）外，还包含通用分支的 host 几何记录（`native`）：7×5×4 @2/3/4 mm 与 61×45×39 @6/8/10 mm，逐格中心、轴列、棱角/普通穿越、斜线与安全距离误差阈值。`transport.py` 的 `check_navigation` 同时核对两组记录及五库/头文件哈希。
- 构建与验证仍用 `rect/nav/build.py`（新 `--out ct-nav-v2`），不修改 `ct-nav-v1`、`liborange` 或旧 `rect_input.py`。GPU 端只完成主机几何与导航记录；后续输运剂量与统计由端到端小样本另行核对。
