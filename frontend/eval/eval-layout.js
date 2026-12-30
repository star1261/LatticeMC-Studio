'use strict';
// This shell lives in the workbench. It contains no archive-derived markup.
// Study labels, ROI names and server diagnostics are assigned via textContent.
(()=>{
const icon=name=>'<svg class="ico" aria-hidden="true"><use href="#i-'+name+'"></use></svg>';
const button=(id,title,glyph,text='')=>`<button type="button" id="ev${id}" title="${title}" aria-label="${title}">${icon(glyph)}${text}</button>`;
const tick=(key,name)=>`<label><input type="checkbox" data-ev="${key}">${name}</label>`;
const range=(key,name,a,b,step=1)=>`<input type="range" min="${a}" max="${b}" step="${step}" data-ev="${key}" aria-label="${name}">`;
const num=(key,name,a,b,step='any')=>`<input type="number" aria-label="${name}" min="${a}" max="${b}" step="${step}" data-ev="${key}">`;
const labels=['矢状位','冠状位','轴位','三维剂量'];
const pane=i=>`<div class="ev-pane" data-axis="${i}">
 <div class="ev-caption">
   <strong>${labels[i]}</strong>${i!==3?`<span id="evCount${i}"></span><span class="ev-coordinate" id="evMm${i}"></span>`:
   `<select data-ev="mode" aria-label="三维显示" id="evMode"><option value="iso">等剂量面</option><option value="cloud">剂量云</option><option value="mip">最大值投影</option></select>`}
   <span class="ev-grow"></span>
   ${i===3?`<button id="evClipQuick" title="按当前切面剖切" type="button">${icon('slices')}剖切</button>`:''}
   ${button('Fit'+i,'复位'+labels[i],'focus')}${button('Solo'+i,'放大'+labels[i],'wide')}
 </div>
 ${i!==3?`<div class="ev-view"><canvas id="evPlane${i}" tabindex="0" aria-label="${labels[i]} CT 与剂量"></canvas></div>
 <div class="ev-scroll"><button type="button" data-step="-1" aria-label="${labels[i]}上一层">−</button><input type="range" id="evRange${i}" min="0" step="1" aria-label="${labels[i]}层号"><button type="button" data-step="1" aria-label="${labels[i]}下一层">+</button></div>`:
 `<div class="ev-view" id="evScene" tabindex="0" aria-label="三维剂量，拖动旋转，滚轮缩放，单击定位">
   <canvas></canvas><canvas></canvas><span id="evSceneTag"></span><span id="evSceneEmpty" hidden></span>
 </div>
 <div class="ev-cameras">
   <select aria-label="视角" id="evCamera"><option value="">视角</option><option value="oblique">斜视</option><option value="front">前视</option><option value="side">侧视</option><option value="top">轴向</option></select>
   <button type="button" data-view="focus">靶区</button><button type="button" data-view="center">居中</button><button type="button" data-view="full">全域</button>
   <span class="ev-grow"></span><span id="evEngine"></span>
 </div>`}
</div>`;
const controls=()=>`<div id="evTop">
  ${button('Back','返回模拟工作台','prev','工作台')}
  <strong>剂量评价</strong><span id="evCaseTop"></span><span class="ev-grow"></span>
  <a id="evReport" class="ev-link" target="_blank" rel="noopener noreferrer">${icon('report')}原始报告</a>
  <a id="evCompare" class="ev-link" target="_blank" rel="noopener noreferrer">${icon('split')}区域对比</a>
  <a id="evExport" class="ev-link">${icon('out')}三维 NPZ</a>
  ${button('Help','查看操作与单位','help')}
</div>
<section id="evCatalog" aria-labelledby="evCatalogHeading">
 <div class="ev-catalog-head">
   <h2 id="evCatalogHeading">选择剂量结果</h2>
   <input id="evCatalogFind" type="search" autocomplete="off" aria-label="搜索剂量结果" placeholder="病例、方案、种子或编号">
   ${button('CatalogReload','刷新结果列表','history','刷新')}
 </div>
 <p id="evCatalogNote" role="status"></p>
 <div id="evCatalogRows"></div>
</section>
<div id="evTool">
  <div class="ev-seg" id="evSources" aria-label="显示数据">
    <button type="button" data-source="A">剂量 A</button><button type="button" data-source="B">剂量 B</button>
    <button type="button" data-source="delta" title="B 减 A，按相同入射光子数比较">B − A</button>
    <button type="button" data-source="rse" title="按需读取 A 的逐批体素，计算相对标准误">误差 A</button>
  </div>
  <div class="ev-toolset">${tick('ct','CT')}
    <select aria-label="CT 窗预设" id="evWindow">
     <option value="420,45">软组织</option><option value="1800,450">骨窗</option><option value="1500,-500">肺窗</option>
     <option value="4096,1024">宽窗</option><option value="custom">自定义</option>
    </select>
    <label title="窗宽">W ${num('ww','窗宽',1,65536,1)}</label><label title="窗位">L ${num('wl','窗位',-32768,32767,1)}</label>
  </div>
  <div class="ev-toolset">
    ${button('Draw','在任一切面点选两次绘制剖面','edit','画剖面')}
    ${button('Focus','居中放大晶格范围','focus','聚焦晶格')}
    ${button('Max','定位当前三维场的最高值','in','最高值')}
    ${button('Fit','复位四视图','undo','复位')}
    ${button('Expand','收起两侧面板','panels')}
  </div>
  <span class="ev-grow"></span><span id="evUnit">µGy / 10⁶ 入射光子</span>
</div>
<div id="evBody">
 <aside id="evBrowser">
   <div class="ev-section"><strong>${icon('folder')}病例与方案</strong>${button('Reload','刷新结果列表','history')}</div>
   <div class="ev-block" id="evPicks">
    <label><b>A</b><select id="evA" aria-label="结果 A"></select></label>
    <label><b>B</b><select id="evB" aria-label="同病例结果 B"></select></label>
    <div id="evPlan"></div><div id="evOrigin"></div><div id="evPhotons"></div><div id="evGrid"></div>
   </div>
   <div class="ev-section"><strong>${icon('layers')}结构集</strong>${tick('smooth','平滑')}<button type="button" id="evClearRoi">全隐</button></div>
   <div id="evFilter"><input type="search" placeholder="查找 ROI" aria-label="查找 ROI" id="evFind" autocomplete="off">
    <select id="evRole" aria-label="筛选结构"><option value="">全部</option><option value="target">靶区</option><option value="organ">器官</option></select></div>
   <div id="evRoiBar"><span>显示</span><span>结构</span><span id="evRoiUnit">均值 %</span></div>
   <div id="evRois"></div>
   <div id="evRoiNav"><button type="button" id="evRoiLow" title="选中结构内按剂量格中心查找最低值">区域最低</button><button type="button" id="evRoiHigh" title="选中结构内按剂量格中心查找最高值">区域最高</button></div>
   <div class="ev-section"><strong>${icon('cluster')}晶格与射束</strong><span id="evBallCount"></span></div>
   <div class="ev-block" id="evLattice">
     <div class="ev-switches">${tick('showBalls','晶格球')}${tick('showShells','统计壳')}${tick('showPairs','近邻线')}${tick('showPeaks','峰谷点')}${tick('show3DBalls','三维球')}${tick('showIssues','离群球')}</div>
     <div id="evMarkKey" hidden>● 峰值　◆ 谷值　○ 离群</div>
     <div class="ev-inline"><select id="evBall" aria-label="定位晶格球"></select>${tick('beamOn','射束轴')}</div>
     <div id="evBeam" hidden>
      <select id="evPath" aria-label="射束方向或弧段"></select>
      <label id="evAzimuth">方位 ${range('azimuth','弧内方位',0,100,.1)}<output></output></label>
      <label id="evElevation">仰角 ${range('elevation','弧内仰角',0,100,.1)}<output></output></label>
      <div id="evBeamNote">几何示意 · 剂量为全部方向合计</div>
     </div>
   </div>
 </aside>
 <div id="evMiddle">
   <div id="evPanes">${[2,1,0,3].map(pane).join('')}</div>
   <div id="evLegend">
    <span id="evSourceLabel"></span>
    <div id="evBar"><canvas aria-label="当前剂量或统计误差色标" width="768" height="1"></canvas><div id="evTicks"></div></div>
    <span id="evProbe"></span><button id="evUnfold" type="button" hidden>${icon('dvh')}分析</button>
   </div>
   <div class="ev-analysis" id="evAnalysis"></div>
 </div>
 <aside id="evSettings">
   <div class="ev-section"><strong>${icon('setup')}剂量显示</strong>${button('ResetColor','还原显示参数','undo','默认')}</div>
   <div class="ev-block">
    <div id="evDoseOnly">
     <div class="ev-inline">
      <select aria-label="剂量显示方式" data-ev="style">
       <option value="wash">连续色洗</option><option value="lines">等剂量线</option><option value="fill">分级填充</option>
       <option value="bands">等剂量带</option><option value="hotcold">冷热区</option>
      </select>${tick('isolines','叠加线')}
     </div>
     <div class="ev-row" id="evBand" hidden>带宽 % ${num('bandWidth','剂量带总宽度',.01,100)}</div>
     <div id="evHot" hidden><div class="ev-double"><label>冷 ≤ ${num('cold','选中 ROI 冷区上界 %',0,999)}</label><label>热 ≥ ${num('hot','选中 ROI 热区下界 %',.01,1000)}</label></div><span id="evHotRoi"></span></div>
     <div class="ev-row"><span>100% 基准</span><select id="evRefMode" aria-label="剂量基准">
       <option value="A">A 全域最大</option><option value="B">B 全域最大</option><option value="common">两者最大</option>
       <option value="custom">自定义</option></select></div>
     <div class="ev-inline" id="evRefRow"><input type="number" id="evRef" min="0" step="any" aria-label="百分比参考剂量"><span>µGy / 10⁶</span></div>
     <div class="ev-double"><label>下限 % ${num('cut','显示下限 %',0,999)}</label><label>上限 % ${num('upper','显示上限 %',.01,1000)}</label></div>
     <div class="ev-seg" id="evRanges"><button type="button" data-min="0">全范围</button><button type="button" id="evLow" title="将色标放大至 0–10%，更高剂量用最高色显示">0–10%</button><button type="button" data-min="5">≥ 5%</button><button type="button" data-min="20">≥ 20%</button></div>
     <div class="ev-inline">${tick('sqrt','平方根色标')}${tick('hideUpper','隐藏超限')}</div>
    </div>
    <div id="evDiffOnly" hidden><b>剂量差 B − A</b><label class="ev-row">量程 ± % ${num('diffMax','差图量程 %',.01,1000)}</label>
     <label class="ev-row">忽略 ± % ${num('diffCut','差图忽略范围 %',0,999)}</label><div id="evDiffUnit"></div>蓝色降低　红色升高</div>
    <div id="evRseOnly" hidden><b>A · 体素相对标准误</b><label class="ev-row">色标上限 % ${num('rseMax','误差图色标上限 %',.01,1000)}</label><div id="evRseNote"></div></div>
    <label class="ev-row">叠加 ${range('opacity','二维叠加不透明度',0,1,.01)}<output id="evOpacity"></output></label>
   </div>
   <div id="evScale">
    <div class="ev-section"><strong>等剂量等级</strong><button id="evLevels" type="button">全选</button></div>
    <div class="ev-level"><span>开</span><span>色</span><span>剂量 %</span><span>面不透明度</span></div><div id="evLevelsList"></div>
   </div>
   <div class="ev-section"><strong>${icon('cube')}三维显示</strong>${tick('guide','定位面')}</div>
   <div class="ev-block">
    <div class="ev-inline" id="evIsoConfig">${tick('mesh','网格面')}${tick('opaque','实体面')}</div>
    <label class="ev-row" id="evCloudConfig" hidden>云密度 ${range('density','剂量云密度',.2,6,.1)}<output id="evDensity"></output></label>
    <div class="ev-inline"><select data-ev="clip" aria-label="三维剖切"><option value="none">不剖切</option><option value="slice">沿当前切片</option><option value="oblique">自由斜切</option></select>
     <button id="evReverse" type="button">翻转</button></div>
    <div id="evOblique" hidden>
     <label class="ev-row">方位 ${range('az','剖切面方位角',-180,180)}<output id="evAz"></output></label>
     <label class="ev-row">仰角 ${range('el','剖切面仰角',-90,90)}<output id="evEl"></output></label>
     <label class="ev-row">偏移 ${range('offset','沿法线偏移 mm',-400,400)}<output id="evOffset"></output></label>
    </div>
    <div id="evCoverage"></div>
   </div>
 </aside>
</div>
<div id="evStatus">
 <span id="evLps"></span><span id="evHU"></span><span id="evDose"></span><b id="evPct"></b>
 <button id="evError" type="button" title="按需计算 A 已保存体素的相对标准误"></button><span class="ev-grow"></span><span>仅供科研</span>
</div>
<div id="evLoading" hidden><div><span class="ev-spin"></span><strong id="evWait" role="status"></strong><button id="evCancel" type="button">取消</button></div></div>
<div id="evAlert" role="alert" hidden><span></span>${button('Dismiss','关闭提示','x')}</div>
<div id="evManual" hidden>
 <div class="ev-section"><strong>操作与读数</strong>${button('HideHelp','关闭帮助','x')}</div>
 <dl>
  <dt>切片</dt><dd>滚轮切层，Ctrl + 滚轮缩放，拖动平移，右键调窗。双击放大，Esc 返回。</dd>
  <dt>三维</dt><dd>拖动旋转，右键平移，滚轮缩放。单击定位等剂量面最前交点，剂量云与投影定位射线上的最大幅值。标记点可直接定位。</dd>
  <dt>剂量</dt><dd>µGy / 10⁶ 入射光子。默认以 A 的全域最高值为 100%。色标上限以上默认饱和。下限、颜色、剖切只改变显示。</dd>
  <dt>剖面</dt><dd>点击“画剖面”，在切片图上选起点和终点，可跨层。曲线插值与状态栏的原体素读数可能不同。</dd>
  <dt>覆盖</dt><dd>平滑只改变轮廓显示。灰色斜纹为未计分区，琥珀斜纹为误差未知。体素误差只用 A 有效逐批数据计算。三维图中未知处透明。</dd>
  <dt>筛查</dt><dd>同靶区至少有 8 个完整球时，按球核心均值的四分位距筛查。低于 Q1 − 1.5 × IQR 或高于 Q3 + 1.5 × IQR 的球会标记为离群。</dd>
  <dt>晶格</dt><dd>冷热区按选中结构与自设阈值标记。区域极值按剂量格中心选取。射束仅显示几何方向。差图、误差图的晶格标记取自 A。</dd>
 </dl>
</div>`;
window.LmcEvalLayout={controls,icon,labels};
})();
