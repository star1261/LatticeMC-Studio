# Studio 的 ORANGE 体素几何

这里生成 Celeritas 0.7.1 能直接导航的三维规则网格，另提供一个独立的 `liborange.so`。本目录的验证覆盖主机端的几何定位、材料映射与越界。GPU 粒子输运、CPU 与 GPU 剂量一致性要由 Studio 主程序另行验证。

## 现有安装和复核

2026 年 12 月 18 日在 G4-Ubuntu 上安装了 v1。原始库和重新链接的基线逐字节相同。原始库、源码及旧构建目录均只读。新构建目录约 19 MiB，独立安装约 4.7 MiB。以下命令在 WSL 中的 `LatticeGPUStudio` 目录执行。

```bash
set -eu
export G4LAB=/opt/g4lab
rect="$PWD/rect"
sha256sum -c rect/sources-v1.sha256
(cd "$G4LAB" && sha256sum -c "$rect/installation-v1.sha256")
python3 -B -m unittest discover -s rect -p test_rect_input.py -v
python3 -B rect/build_isolated.py check --tag v1
```

`sources-v1.sha256` 核对 4 个脚本或源文件。`installation-v1.sha256` 核对 11 项本机原件、构建产物、合成网格和已安装文件。两组校验全部通过。`check` 会在独立构建目录复用或生成合成网格，运行现成的检查程序。它核对 `/proc/self/maps` 里的实际加载路径，用刻意打乱的几何编号和实例编号独立检查每个体素。

| 合成网格 | 独立定位的体素中心 | 轴向穿越次数 | 斜向穿越次数 | 结果 |
| --- | ---: | ---: | ---: | --- |
| 50³ | 125000 | 780000 | 16862 | 通过 |
| 100³ | 1000000 | 6120000 | 33530 | 通过 |

每种分辨率都从三个轴的正负方向逐列穿过，在每个中心检查最近边界距离和短步上限。另用 24 条共面射线和 168 条空间斜射线，独立求出各平面的交点，再核对每段的材料编号与长度。合成材料按 `(2*x + 3*y + z + x//4 + (y*z)//13) % 5` 编排。三个 Python 用例覆盖轴顺序、数据类型、异常标签与文件保护。

## 库的选择

仅在 CT 进程中将 `$G4LAB/install/lattice-ct-orange` 加至现有库路径最前面。保留原有物理库及 Geant4 路径的相对顺序。下面用检查程序示范，可把 `exe` 换成主程序的绝对路径，并使用主程序原有的依赖库路径。

```bash
(
  set -eu
  ct="$G4LAB/install/lattice-ct-orange"
  original="$G4LAB/install/lattice-03/combined"
  exe="$G4LAB/build/ct-orange/v1/probe"
  export LD_LIBRARY_PATH="$ct:$original:$G4LAB/install/geant4/lib"
  resolved=$(ldd "$exe" | awk '$1=="liborange.so" {print $3}')
  test "$resolved" = "$ct/liborange.so"
  printf '%s  %s\n' 0ba4c21a44c5627db6ed7845358d0b049090b9bc59c6e31e75af771ef933ba34 "$resolved" | sha256sum -c -
)
```

加载原版库会令矩形网格中间层缺少编号占位，导致后续叶子体积的编号错位，可能在初始化材料表时越界。请在启动进程前校验库。`rect.json` 记录了本机的依赖、补丁和生成器摘要。v1 的摘要只针对本次构建，编译路径或工具链变化都可能改变二进制摘要。

## 从现有目标文件独立重建

此方法依赖 `$G4LAB/install/lattice-03` 下同版本的 `tree` 源码、`build` 中的 Ninja 构建记录和 86 个 ORANGE 目标文件，以及 `combined` 下含摘要的定制库。它还需要原有的 Geant4 和 CUDA 库。本机使用 Release、ORANGE、CGS、CUDA 12.9、架构 120、GCC 13.3.0、GNU ld 2.42、Python 3.12.3。

已有 v1 时，可另取一个未使用的标签测试重建。以下两行只写新构建目录，保留安装位置。

```bash
python3 -B rect/build_isolated.py build --tag trial1
python3 -B rect/build_isolated.py test --tag trial1
```

在具备上述依赖且尚未安装的同构环境，可按下列顺序首次安装。构建和安装均拒绝覆盖已有目录。安装步骤先检查新库，复制两个文件后再从最终路径执行同样的检查。

```bash
python3 -B rect/build_isolated.py build --tag v1
python3 -B rect/build_isolated.py install --tag v1
python3 -B rect/build_isolated.py check --tag v1
```

构建脚本先按原链接顺序重现基线并比较 SHA-256。随后只在独立目录复制和修改 `src/orange/detail/UniverseInserter.cc`，重编一个目标文件并重新链接。补丁在 `VecLabel` 重载中为每个结构体素补齐空的 `VolumeId`、`VolumeInstanceId`。体素的材料由对应叶子体积提供。源码与二进制分发应保留 Celeritas 及其依赖的许可声明。

## 数据接口

输入是边长 300 mm 的立方体，每边 50 或 100 格，对应 6 或 3 mm。原点位于中心，三轴均从负向正排列。每格一个无符号字节，偏移量为 `(x*n+y)*n+z`。输入须先完成坐标配准、重采样和组织分类。生成器不解释 DICOM 或 HU 值。体素和生成的几何文件都含有空间结构，需按原数据的隐私要求保存。

| 数值 | 物质 | 叶子体积名 |
| ---: | --- | --- |
| 0 | 体模内空气 | AirInsert |
| 1 | 水 | Water |
| 2 | 充气肺 | LungInsert |
| 3 | 软组织 | SoftInsert |
| 4 | 皮质骨 | BoneInsert |

```bash
python3 -B rect/rect_input.py voxels.u8 phantom.json --n 100
```

也可在 Python 中调用 `from rect.rect_input import write_geometry` 和 `write_geometry("phantom.json", labels, n)`。相同内容可复用，已有不同内容的文件会被保留并报错。

GPU 初始化时，Geant4 负责登记上述五个体积和外部空气体积 `World`，每个标签对应唯一放置。`SetupOptions::geometry_file` 指向生成的 `phantom.json`。几何单位是厘米，外层世界边长 60 cm，体模边长 30 cm，由外层盒裁剪边缘体素。计分包含 `AirInsert`，排除 `World`。原生 Geant4 参考路径需要单独构造对应体素，并保留相邻同材质之间的边界。

上游 `RectArrayTracker` 不允许从内部网格面上直接初始化。精确同时穿过多张网格面的棱角轨迹没有纳入上述验证。该版本也未实现矩形网格的 `local_parent` 和 `local_vol_level`，不要请求完整体积实例路径或开启依赖它的灵敏探测器回调。

## 原生网格写入器（0.14 之后）

`rect_input.py` 及其 50³/100³ 输出和 `rect.json` 收据保持逐字节不变。原生 CT 与旧版 1 毫米网格使用独立模块 `rect/rect_input_native.py`：

- 输入为 z-fastest 的 `ct-material.u8`（材料网格与剂量网格相同）及 `(nx,ny,nz)`、`(dx,dy,dz)` 毫米间距；三轴各自生成边界数组 `edges[a][j] = -h_a + j·d_a`（厘米），体模与世界盒按各轴半宽生成，世界在体模外每侧保留 150 毫米空气。
- `rect/nav/overlay.py` 的 `geometry_bytes_native(labels, shape, spacing_mm)` 在根体积原有低位标志之外加 `0x5a10` 标记和 `GENERIC=0x100` 位（结果 `0x5b15`）；旧 `geometry_bytes(labels,n)` 仍输出原先的 `0x5a15` 字节，供旧 50³/100³ 与历史回归使用。
- 命令行示例：`python3 -B rect/rect_input_native.py labels.u8 phantom.json --shape 61 45 39 --spacing 6 8 10`。实际工作台由 `transport.py` 在运行目录写出 `ct-geometry.json` 并调用 overlay 生成 `phantom.json`。
- 该写入器只做几何编码，不做坐标配准或材料分类；原始几何与病例数据按本机隐私要求保存。
