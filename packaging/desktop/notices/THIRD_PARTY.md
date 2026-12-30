# Windows 桌面包的第三方组件

本文仅适用于含运行库的 Windows x64 / WSL 2 安装包。源码仓库不附带这些二进制文件和物理数据归档。下列路径相对于安装目录，代码与能谱来源见 `Studio/NOTICE.md`。

This product includes software developed by Members of the Geant4 Collaboration ( http://cern.ch/geant4 ).

## 计算引擎

| 组件 | 随包文件和说明 |
| --- | --- |
| CLHEP 2.4.7.1 与 VDT 0.3.7 | Geant4 内置的 CLHEP 派生库和 VDT 头文件。见[对应源码与重新链接](licenses/CLHEP.md)。 |
| [CUDA Runtime 12.9.79](https://docs.nvidia.com/cuda/archive/12.9.1/eula/index.html) | 仅随应用提供 Linux x86_64 的 `libcudart.so.12`，位于引擎归档。保留 `ThirdParty/CUDA-12.9.79-LICENSE.txt`。使用及转发此组件须遵守其中的许可范围、限制、知识产权和分发条件。未授予提取并作为通用 SDK 单独分发的权利。 |

其他原生库的署名、许可和例外见 `Studio/licenses/` 中的 `Native-NOTICES.txt`、`Celeritas-NOTICES.txt` 和各许可原文。Geant4 数据的来源、版本和摘要见 `Physics/SOURCES.json`。请保留原始归档内的说明，按[官方引用表](https://geant4.web.cern.ch/download/data_files_citations)引用所用数据。

## Windows 工作台

| 组件 | 随包文件和说明 |
| --- | --- |
| Microsoft WebView2 SDK 1.0.4443.33 | 程序使用 Core、WinForms、Loader。保留 `ThirdParty/WebView2-LICENSE.txt`、`ThirdParty/WebView2-NOTICE.txt`。包内含微软原始安装引导程序。WebView2 Evergreen 运行时按[微软安装说明](https://learn.microsoft.com/microsoft-edge/webview2/concepts/distribution)另行安装，适用微软条款。 |
| [CPython 3.14.7 x64](https://docs.python.org/release/3.14.7/license.html) | 按应用需求选取运行时和标准库。PSF、微软可再分发组件及其他声明见 `Desktop/LICENSE.txt`。附 [Python 内嵌组件](licenses/Python-NOTICES.txt) 和 [Windows 补充许可](licenses/Windows-NOTICES.txt)，包括 OpenSSL、libffi、Expat、Unicode、SQLite、bzip2、liblzma、Zstandard、zlib、zlib-ng、LibTomMath 等。 |
| Tcl / Tk 9.0.4 | 图形文件选择与导入。见 `ThirdParty/tcl-license.terms` 和 `ThirdParty/tk-license.terms`。 |
| NumPy 2.5.3 / SciPy 1.18.1 | 数值和科学计算。见 `numpy-2.5.3.dist-info/licenses/` 与 `scipy-1.18.1.dist-info/LICENSE.txt`，含 OpenBLAS、LAPACK、GCC 运行库例外等条款。 |
| Pillow 12.3.0 | 图像处理和编解码。见 `pillow-12.3.0.dist-info/licenses/`。 |
| pydicom 3.0.2 | DICOM 解析。见 `pydicom-3.0.2.dist-info/licenses/`。打包时移除初始化中自动加载示例的入口及测试影像。 |

上述 Python 包路径从 `Desktop/Lib/site-packages/` 算起。Windows、.NET Framework、WSL、Ubuntu、系统图形驱动及系统提供的 Xerces-C、OpenMP 等由用户环境提供。构建工具 Git、CMake、Ninja、编译器和完整 CUDA Toolkit 不随包分发。
