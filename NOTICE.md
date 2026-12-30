# 许可与致谢

LatticeMC Studio 的原创代码和文档适用[学习与非商业科研许可](LICENSE)。非商业学习、教学和科研免费，商用须事先取得著作权人的书面授权。第三方代码、改编部分和数据沿用各自条款。项目独立开发，未获上游项目或能谱作者背书。

## 代码来源

This product includes software developed by Members of the Geant4 Collaboration ( http://cern.ch/geant4 ).

- **[Geant4 11.4.3](licenses/Geant4.txt)**　用于 CPU 参考计算。项目适配了光子与带电粒子输运、能损涨落模型及测试程序。见[附加声明](licenses/Native-NOTICES.txt)。
- **[Celeritas 0.7.1](licenses/Celeritas.txt)**　改编了 CT 输入、ORANGE 导航、预步进、带电粒子步进和队列调度。双许可部分选用 [MIT](licenses/MIT-Celeritas.txt)，[其他来源和例外](licenses/Celeritas-NOTICES.txt)保留各自条款。
- **其他依赖**　CLHEP 与 VDT 见 [LGPLv3](licenses/LGPL-3.0.txt) 和 [GPLv3](licenses/GPL-3.0.txt)。另见 [PTL](licenses/MIT-PTL.txt) 和 [nlohmann/json](licenses/MIT-nlohmann-json.txt) 的许可。

改编位置包括 `engine/src/UrbanLoss.hh`、`TrackPool.cuh`、`deferred.cu`、`charged_lanes.cu`、`device_loop.cu`、`urban_action.cu` 和 `engine/support/`。CT 输入文件与上游版本的对应关系见源码中的 `engine/src/ct_input/LICENSE.md` 和 `version.json`。

## 公开光子能谱

L. Brualla, M. Rodriguez, J. Sempau, P. Andreo, Radiation Oncology 14, 6 (2019). [论文与许可声明](https://doi.org/10.1186/s13014-018-1186-8) · [补充表 1](https://static-content.springer.com/esm/art%3A10.1186%2Fs13014-018-1186-8/MediaObjects/13014_2018_1186_MOESM1_ESM.tex)。

论文正文采用 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)（[离线许可原文](licenses/CC-BY-4.0.txt)）。作者说明，除另有标注外，随文公开的数据适用 [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/)。

`resources/6mv.csv` 与 `resources/6fff.csv` 由公开表格转换而来。项目为每个 50 keV 分组取能量中点，将微分注量转换成成比例的整数计数并约去公因子。两列数据不包含原始空间分布、方向、不确定度或设备配置。

从源码构建时需另行获取 Geant4 物理数据，见[官方下载](https://geant4.web.cern.ch/download/11.4.3.html)和[数据引用说明](https://geant4.web.cern.ch/download/data_files_citations)。
