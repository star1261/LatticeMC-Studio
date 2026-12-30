"""Read-only end-to-end analysis checks on the integration_queue synthetic fixture."""
from __future__ import annotations

import argparse
import base64
import json
import os
from pathlib import Path
import sys
import tempfile
import threading
import time
from types import SimpleNamespace

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE)]
from ct_view_browser import browser, evaluate
import records
import server
import settings as st

READY = """document.querySelectorAll('.dose').length===3&&
 !document.getElementById('workspace').hidden&&!document.querySelector('#frames.loading')&&
 [...document.querySelectorAll('.dose')].every(i=>i.textContent.length>0)"""


def fixture(root):
    st.check((root/"verified.json").is_file(), "请使用 integration_queue 的合成归档。")
    cases, results = root/"cases", root/"results"
    history = records.read_history(results, cases)
    st.check({job["config"]["case_id"] for job in history} == {"ctblank", "ctdense"}
             and len(history) == 10 and all(j["state"] == "complete" for j in history),
             "本检查仅用于两病例十组任务的合成归档。")
    app = SimpleNamespace(cases=cases, lock=threading.Lock(), history=history, tick=lambda: None,
                          completed=lambda key: records.folder(results, key))
    return app


def wait(send, expr=READY):
    until = time.monotonic()+30
    while time.monotonic() < until:
        error = evaluate(send, "document.getElementById('error')?.textContent||window.failures?.join(' ')")
        if error:
            raise ValueError(error)
        if evaluate(send, "document.getElementById('frames')&&("+expr+")"):
            return
        time.sleep(.09)
    print(evaluate(send, "document.body.innerText.slice(0,800)"))
    raise AssertionError(expr)


def test(send, url, key, peer, dense, width, path):
    def choose(field, record):
        evaluate(send, "change('"+field+"',[...byId('"+field+"').options].find(o=>"
                 "o.text.endsWith('#"+record[-8:]+"')&&o.text.includes('GPU')).value);true")

    def selected(*keys):
        return evaluate(send, "[...byId('methods').querySelectorAll('a')].map(a=>a.getAttribute('href'))") == [
            "results/"+k+"/report.html" for k in keys]

    send("Emulation.setDeviceMetricsOverride", width=width, height=975, deviceScaleFactor=1, mobile=False)
    send("Page.enable")
    send("Page.addScriptToEvaluateOnNewDocument", source="""
window.failures=[];
window.addEventListener('error',e=>window.failures.push(e.message));
window.addEventListener('unhandledrejection',e=>window.failures.push(String(e.reason)));
window.byId=k=>document.getElementById(k);
window.change=(k,v)=>{byId(k).value=v;byId(k).dispatchEvent(new Event("change",{bubbles:true}))};
""")
    send("Page.navigate", url=url+"review.html#"+key)
    wait(send)
    st.check(evaluate(send,"byId('methods').querySelector('a').getAttribute('href')==='results/"+key+"/report.html'"
                         "&&byId('b').value===''&&byId('dvh').querySelectorAll('path').length===1"),
             "书签应仅载入所选任务 A。")
    choose('b', peer)
    wait(send,READY+"&&byId('dvh').querySelectorAll('path').length===2")
    st.check(selected(key, peer), "打开的参考和对照结果与选择不一致。")
    if path:
        path.write_bytes(base64.b64decode(send("Page.captureScreenshot", format="png")["data"]))
    for w in [width, 1024, 768, 375, 320, width]:
        send("Emulation.setDeviceMetricsOverride", width=w, height=975, deviceScaleFactor=1, mobile=False)
        diff = evaluate(send, "document.documentElement.scrollWidth-innerWidth")
        st.check(diff <= 1, f"宽度 {w} 出现整页水平滚动 {diff}。")
    st.check(evaluate(send, "byId('case').value==='ctblank'&&byId('all').rows.length===13&&"
             "byId('dvh').querySelectorAll('path').length===2"), "初始两计划或区域数目错误。")
    st.check(evaluate(send, """(async()=>{
     const r=await fetch('api/review',{method:'POST',headers:{'Content-Type':'application/json'},
       body:JSON.stringify({op:'list'})});
     return r.status===403;
    })()"""), "缺少请求标记时没有拒绝读取。")
    print("PASS responsive dual-plan", flush=True)
    evaluate(send, "change('stepGrid','0');true")
    st.check(evaluate(send, "+byId('slice').max===75"), "没有按 A 网格切层。")
    evaluate(send, "byId('forward').click();true")
    wait(send, READY+"&&byId('position').textContent.includes('71.75')")
    evaluate(send, "byId('focus').selectedIndex=1;byId('focus').dispatchEvent(new Event('change'));true")
    wait(send, READY+"&&byId('position').textContent.includes('68.75')")
    evaluate(send, "change('stepGrid','ct');true")
    st.check(evaluate(send, "+byId('slice').max===38"), "原始 CT 层数有误。")
    evaluate(send, "byId('add').click();byId('apply').click();true")
    wait(send, "!byId('data').hidden&&!byId('apply').disabled&&byId('roi').value==='c0'")
    st.check(evaluate(send, "byId('measures').rows[1].cells[1].textContent==='完整'"), "自定义球形未计算。")
    before = evaluate(send, "[byId('a').value,byId('b').value,byId('measures').rows[5].cells[1].textContent]")
    evaluate(send, "byId('swap').click();true")
    wait(send, READY+"&&!byId('apply').disabled&&!byId('data').hidden&&byId('roi').value==='c0'")
    after = evaluate(send, "[byId('b').value,byId('a').value,byId('measures').rows[5].cells[2].textContent]")
    st.check(before == after, "交换 A/B 后位置或重算结果不一致。")
    evaluate(send, "byId('swap').click();true")
    wait(send, READY+"&&!byId('apply').disabled&&!byId('data').hidden&&byId('roi').value==='c0'")
    print("PASS native, dose and swap", flush=True)
    for i, kind in enumerate(("box", "shell"), 1):
        evaluate(send, f"change('kind','{kind}');byId('apply').click();true")
        wait(send, f"byId('roi').value==='c{i}'&&!byId('data').hidden")
    evaluate(send, "change('roi','c0');byId('iso').click();byId('forward').click();true")
    wait(send)
    st.check(evaluate(send, "byId('kind').value==='sphere'&&!byId('isoNote').hidden"),
             "先前区域或等剂量线未正确恢复。")
    evaluate(send, "change('dvhScale','sqrt');true")
    st.check(evaluate(send, "byId('dvh').textContent.includes('平方根')"), "没有切换剂量横轴。")
    st.check(evaluate(send, r"""(async()=>{
      const impl=HTMLAnchorElement.prototype.click;
      const fetches=[];
      try{
        HTMLAnchorElement.prototype.click=function(){fetches.push(fetch(this.href).then(r=>r.text()))};
        byId('json').click();byId('csv').click();
      }finally{HTMLAnchorElement.prototype.click=impl;}
      const [j,csv]=await Promise.all(fetches),s=JSON.parse(j);
      return s.selected.region.kind==='sphere'&&s.selected.items[0].values.dvh.length===101
        &&s.studies.length===2&&csv.includes('DVH_D100')&&csv.split('\r\n').length===15;
    })()"""), "JSON 或 CSV 未能保留两份结果和新增区域。")
    evaluate(send, """byId('radius').value='-1';byId('radius').dispatchEvent(new Event('input'));
       byId('apply').click();true""")
    st.check(evaluate(send, "byId('data').hidden&&byId('csv').disabled&&byId('json').disabled"),
             "无效尺寸不应沿用旧数据。")
    print("PASS sphere, box, shell, linked slice, scales, CSV and JSON", flush=True)
    evaluate(send, "change('roi','p4');true")
    wait(send, "byId('resultNote').textContent.includes('已覆盖')&&byId('measures').rows[5].cells[3].textContent==='—'")
    evaluate(send, "change('roi','p5');true")
    wait(send, "byId('dvh').textContent.includes('未取得')")
    evaluate(send, "change('roi','p1');document.querySelector('[data-axis=mpr]').click();true")
    wait(send, READY+"&&byId('frames').innerText.includes('矢状位')")
    evaluate(send, "change('b','');true")
    wait(send, READY+"&&byId('source').hidden&&byId('dvh').querySelectorAll('path').length===1")
    print("PASS partial, unscored, MPR and single", flush=True)
    evaluate(send, "change('case','ctdense');true")
    wait(send, "byId('workspace').hidden&&byId('a').value===''&&byId('b').disabled")
    choose('a', dense[0])
    wait(send, READY+"&&byId('case').value==='ctdense'")
    # Six ROIs plus the heading. Do not assume opening A also chooses a B.
    st.check(selected(dense[0]) and evaluate(send, "byId('all').rows.length===7&&byId('b').value===''&&"
             "!byId('roi').querySelector('[value=c0]')"), "切换后应仅显示所选病例 A 的六个区域。")
    choose('b', dense[1])
    wait(send, READY+"&&byId('case').value==='ctdense'&&byId('dvh').querySelectorAll('path').length===2")
    st.check(selected(*dense) and evaluate(send, "byId('all').rows.length===13&&!byId('roi').querySelector('[value=c0]')"),
             "对照记录或病例区域归属错误。")
    evaluate(send, "change('case','ctblank');true")
    wait(send, "byId('workspace').hidden&&byId('a').value===''&&byId('b').disabled")
    choose('a', key)
    wait(send)
    st.check(selected(key) and evaluate(send, "!!byId('roi').querySelector('[value=c0]')"),
             "返回以前的病例丢失了自定义区域。")
    evaluate(send, "change('a',[...byId('a').options].find(o=>o.textContent.includes('3×4×5')).value);true")
    wait(send)
    evaluate(send, "byId('add').click();byId('apply').click();true")
    wait(send, "!byId('apply').disabled&&!byId('data').hidden")
    print("PASS switch cases and grid", evaluate(send, "byId('status').textContent"), flush=True)


def run(root, width, path):
    app = fixture(root)
    eligible = [j for j in app.history if j["config"]["case_id"] == "ctblank"
                and j["config"]["scoring"].get("storage") == "standard"]
    primary = next(j for j in eligible if len(j["config"]["points"]) == 10)
    peer = next(j for j in eligible if len(j["config"]["points"]) == 1
                and j["config"]["seed"] == primary["config"]["seed"])
    dense = [j["id"] for j in app.history if j["config"]["case_id"] == "ctdense"
             and j["config"]["seed"] == primary["config"]["seed"]]
    st.check(len(dense) == 2, "合成归档应包含第二例同一种子的两份计划。")
    with tempfile.TemporaryDirectory() as tmp, server.LocalServer(app) as service:
        thread = threading.Thread(target=service.serve_forever, daemon=True)
        thread.start()
        try:
            with browser(os.environ["LATTICE_TEST_BROWSER"], Path(tmp), width, 975) as send:
                test(send, service.url, primary["id"], peer["id"], dense, width, path)
        finally:
            service.shutdown()
            thread.join(10)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("--width", type=int, default=1440)
    p.add_argument("--screenshot", type=Path)
    args = p.parse_args()
    run(args.root.resolve(), args.width, args.screenshot)
