(() => {
  "use strict";
  const $ = id => document.getElementById(id);
  const match = /\/results\/([0-9]{8}-[0-9]{6}-[a-f0-9]{8})\/lattice\.html$/.exec(location.pathname);
  function fail(message, retry) {
    document.querySelector("main").hidden = true;
    $("load").hidden = false;
    $("export").hidden = true;
    $("loadTitle").textContent = "未能打开晶格峰谷分析";
    $("loadMessage").textContent = message;
    $("retry").hidden = !retry;
  }
  async function load() {
    if (!match || !/^https?:$/.test(location.protocol)) {
      fail("请从工作台的运行记录重新打开一份已完成的独立计分任务。",false);
      return;
    }
    $("retry").hidden = true;
    $("loadTitle").textContent = "正在准备晶格峰谷分析";
    $("loadMessage").textContent = "正在核对已有结果并提取近邻连线。大型归档可能需要几分钟，不会重新执行模拟。";
    try {
      const response = await fetch("../../api/lattice", {
        method:"POST", headers:{"Content-Type":"application/json","X-Lattice":"1"},
        mode:"same-origin", cache:"no-store", redirect:"error",
        body:JSON.stringify({id:match[1]})
      });
      const payload = await response.json();
      if (!response.ok || payload.error) {
        fail(typeof payload.error==="string" && payload.error ? payload.error :
          "归档暂不可用。请确认任务已完成且保留原始剂量文件。",true);
        return;
      }
      try {
        displayLattice(payload);
      } catch {
        fail("本次结果与分析页面的版本不一致。请重新打开运行记录。",true);
      }
    } catch {
      fail("工作台未返回有效数据。请确认本地工作台仍在运行，再重新读取。",true);
    }
  }
  $("retry").onclick = load;
  load();
})();
