"""Use a temporary browser and two synthetic CT inputs. No transport is launched."""
from __future__ import annotations

import argparse
import base64
import os
from pathlib import Path
import sys
import tempfile
import threading
import time

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent),str(HERE)]
from ct_view_browser import browser,evaluate
import experiment_plan as plan
import integration_layout as layouts
import integration_queue
import records
import server
import settings as st
import workbench


def wait(send,expr):
    until=time.monotonic()+25
    while time.monotonic()<until:
        if evaluate(send,expr):return
        error=evaluate(send,"document.getElementById('error')?.textContent")
        if error:raise ValueError(error)
        time.sleep(.08)
    raise AssertionError(expr)


def screenshot(send,path):
    if path:path.write_bytes(base64.b64decode(send("Page.captureScreenshot",format="png")["data"]))


def history_check(send,app,source,starts,engine,flights):
    """An old design can be viewed and resumed without rebuilding its modes."""
    spec=dict(name="已登记的对照实验",plans=source["plans"][:1],grids=source["grids"][:1],
              packets=[200],seeds=[327193909],flights=flights,engine=engine,threads=4,
              storage="compact",save_grid=False,segment_packets=100,adaptive=False,margin_mm=10)
    key=plan.create(app,spec,plan.prepare(app,spec)[1]["digest"])
    before,state=plan.read(app,key)
    state.update(state="paused",detail="测试已暂停。")
    plan.longjob._atomic(plan.folder(app,key)/"state.json",state)
    draft=evaluate(send,"build()")
    evaluate(send,"document.getElementById('reload').click();true")
    choice="[...document.querySelectorAll('#queue .batch')].find(b=>b.querySelector('small').textContent==='"+key+"')"
    wait(send,"!!"+choice)
    old=list(starts)
    # A stale control from the previous detail must never start the newly
    # selected ID while the server is still returning its immutable design.
    evaluate(send,"(()=>{const stale=document.querySelector('#controls button');"+
             choice+".click();stale.click();return true;})()")
    wait(send,"document.getElementById('detail')?.textContent.includes('"+key+"') && "+
         "document.querySelector('#controls button')?.textContent==='继续实验'")
    text=evaluate(send,"document.getElementById('tasks').innerText")
    labels=st.flight_capabilities()["labels"]
    st.check(all(labels[m] in text for m in flights),"历史对照方式被修改。")
    st.check(evaluate(send,"document.querySelectorAll('#tasks tbody tr').length") == len(flights),
             "历史对照任务数异常。")
    st.check((engine!="pair" or evaluate(send,"document.getElementById('detail').innerText.includes('双端对照')"))
             and evaluate(send,"build()")==draft,
             "旧批次错误地改变新建实验或丢失双端记录。")
    st.check(starts==old,"队列切换时旧按钮启动了新选择的批次。")
    evaluate(send,"document.querySelector('#controls button').click();true")
    wait(send,"!inFlight && !document.querySelector('#controls button').disabled")
    st.check(starts==old+[key] and plan.read(app,key)==(before,state) and not app.history and evaluate(send,"build()")==draft,
             "历史批次续算未沿用原有登记内容。")


def run(folder,width,screen):
    root=records.initialize(folder/"study")
    integration_queue.second_case(root)
    for name in ("lattice","arc"):layouts.prepare(root,name,4)
    app=workbench.Studio(root)
    app.environment.update(state="ready",message="合成数据测试")
    starts=[]
    app.experiments.start=starts.append  # Capture the ID without starting a worker.
    with server.LocalServer(app) as service:
        worker=threading.Thread(target=service.serve_forever,daemon=True)
        worker.start()
        try:
            with browser(os.environ["LATTICE_TEST_BROWSER"],folder,width,975) as send:
                send("Emulation.setDeviceMetricsOverride",width=width,height=975,deviceScaleFactor=1,mobile=False)
                send("Page.navigate",url=service.url+"experiments.html")
                wait(send,"!!document.querySelector('#plans input')")
                st.check(evaluate(send,"""(()=>{
                    const el=id=>document.getElementById(id);
                    const change=(id,value)=>{el(id).value=value;el(id).dispatchEvent(new Event('input',{bubbles:true}))};
                    const engines=[...el('engine').options].map(o=>o.value+'='+o.textContent);
                    if(engines.join()!=='gpu=GPU 加速,cpu=CPU（Geant4）'||el('flight')||
                        /优化调度|追踪|综合加速|Woodcock|双端/.test(el('settings').textContent))return false;
                    if(el('engine').value!=='gpu'||build().flights.join()!=='grouped'||
                        !el('threadBox').hidden||!el('threads').disabled)return false;
                    change('segment','200');
                    if(build().flights.join()!=='standard'||build().segment_packets!==200)return false;
                    change('segment','100');
                    el('adaptive').click();
                    if(build().flights.join()!=='standard'||!build().adaptive)return false;
                    el('adaptive').click();
                    if(build().flights.join()!=='grouped')return false;
                    change('engine','cpu');change('threads','4');
                    if(el('threadBox').hidden||el('threads').disabled||build().engine!=='cpu'||
                       build().threads!==4||build().flights.join()!=='standard')return false;
                    change('engine','gpu');
                    const caps=listing.flight_capabilities;
                    try{
                      listing.flight_capabilities={...caps,fixed_gpu:['hybrid']};
                      if(build().flights.join()!=='hybrid')return false;
                      delete listing.flight_capabilities;
                      if(build().flights.join()!=='standard')return false;
                    }finally{listing.flight_capabilities=caps;}
                    return build().flights.join()==='grouped'&&build().threads===16;
                })()"""),"新建批量实验的两种计算模式、默认值或兼容逻辑不符。")
                if width >= 761:
                    st.check(evaluate(send, """(()=>{
                      const rect=s=>document.querySelector(s).getBoundingClientRect();
                      return rect('.settings-scroll').bottom<=rect('aside .footer').top+1 &&
                             rect('#engine').bottom<=rect('.settings-scroll').bottom &&
                             rect('#preview').bottom<=innerHeight;
                    })()"""),"实验参数遮挡预览入口。")
                evaluate(send,"""document.querySelector('#plans input').click();
                    const el=document.getElementById('case');
                    el.selectedIndex=1;el.dispatchEvent(new Event('change',{bubbles:true}));true""")
                wait(send,"document.querySelector('#plans input')?.value.startsWith(document.getElementById('case').value+'/')")
                evaluate(send,"""document.querySelector('#plans input').click();
                    const section=document.querySelector('#specific article:not([hidden])');
                    section.querySelector('input[type=checkbox]').checked=true;
                    section.querySelector('input[data-key="core"]').value='2.5';
                    section.querySelector('textarea').value='-15 15 -20 20 -20 20';
                    document.getElementById('grids').value='原生, 5×6×7';
                    document.getElementById('grids').dispatchEvent(new Event('input',{bubbles:true}));
                    document.getElementById('extent').value='local';
                    document.getElementById('name').value='双病例 · 剂量网格对照';
                    document.getElementById('preview').click();true""")
                wait(send,"!!document.querySelector('#coverage button')")
                evaluate(send,"document.querySelector('#coverage button').click();true")
                wait(send,"!document.getElementById('previewCard').hidden && !document.querySelector('#coverage button') && !document.getElementById('register').disabled")
                st.check(evaluate(send,"""document.querySelectorAll('#coverage article').length===4&&
                      document.getElementById('count').textContent==='8 项任务'&&
                      document.getElementById('projection').innerText.includes('GPU 加速')&&
                      !/追踪|双端|优化调度|Woodcock|综合加速/.test(document.getElementById('projection').innerText)&&
                      preview.cost.jobs===8&&preview.cost.photons===15360000"""),"预览组合数量或光子数错误。")
                evaluate(send,"""const basis=document.getElementById('basis');
                    basis.value='all_seeds';
                    basis.dispatchEvent(new Event('input',{bubbles:true}));
                    document.getElementById('photons').value='3840000';
                    document.getElementById('preview').click();true""")
                wait(send,"!document.getElementById('previewCard').hidden && !document.getElementById('register').disabled")
                st.check(evaluate(send,"""document.getElementById('coverage').innerText.includes('1,920,000')&&
                        document.getElementById('coverage').innerText.includes('3,840,000')&&
                        document.getElementById('packetBox').hidden&&!document.getElementById('photonBox').hidden"""),
                         "按跨种子合计换算的光子数没有正确显示。")
                evaluate(send,"document.getElementById('register').click();true")
                wait(send,"document.querySelectorAll('#tasks tbody tr').length===8")
                st.check(evaluate(send,"document.documentElement.scrollWidth<=innerWidth"),"页面溢出。")
                st.check(evaluate(send,"document.querySelector('#controls button').textContent==='启动实验'"),"实验控制异常。")
                evaluate(send,"scrollTo(0,0);true")
                screenshot(send,screen)
                send("Page.navigate",url=service.url+"experiments.html")
                wait(send,"document.querySelectorAll('#tasks tbody tr').length===8")
                items=app.experiments.catalog()
                st.check(len(items)==1 and items[0]["state"]=="ready" and not app.history and not starts,"刷新时误启动。")
                batch,state=plan.read(app,items[0]["id"])
                st.check(batch["spec"]["engine"]=="gpu" and batch["spec"]["flights"]==["grouped"] and
                         batch["cost"]["photons"]==15360000 and
                         all(plan.cfg_for(batch,t)["flight"]=="grouped" for t in batch["tasks"]),
                         "GPU 批次未采用指定的计算方式。")
                st.check(len({x["case_id"] for x in batch["spec"]["plans"]})==2 and
                         all("bounds_rel_mm" not in g for g in batch["spec"]["grids"]),"完整计分恢复错误。")
                st.check(batch["spec"]["budget"] == dict(basis="all_seeds",photons=[3840000])
                         and all(t["packets"] == 200 for t in batch["tasks"]), "登记时改变了光子数。")
                extra=[t["cfg"]["scoring"] for t in batch["templates"] if t["cfg"]["scoring"].get("organs")]
                st.check(len(extra)==2 and all(v["limits"]==dict(core=.025) and
                         v["extra_boxes"]==[[[-15,15],[-20,20],[-20,20]]] for v in extra),"额外保存设置跨病例。")
                for engine in ("cpu","gpu"):
                    evaluate(send,"""(()=>{
                      if(!choose.size)document.querySelector('#plans input').click();
                      const change=(id,v)=>{const el=document.getElementById(id);el.value=v;
                        el.dispatchEvent(new Event('input',{bubbles:true}));};
                      const mode='"""+engine+"""';
                      change('engine',mode);change('name','合成'+mode);change('threads',4);
                      if(mode==='gpu'){change('packets',700);document.getElementById('adaptive').click();}
                      document.getElementById('preview').click();return true;
                    })()""")
                    wait(send,"!!preview&&!document.getElementById('register').disabled")
                    st.check(evaluate(send,"preview.cost.jobs===2 && preview.spec.flights.join()==='standard'"),
                             "兼容模式的任务数或参数错误。")
                    if engine=="cpu":
                        st.check(evaluate(send,"""document.getElementById('projection').innerText.includes('CPU（Geant4）')&&
                                       !document.getElementById('projection').innerText.includes('GPU')"""),
                                 "CPU 预览仍显示 GPU 配置。")
                    evaluate(send,"document.getElementById('register').click();true")
                    wait(send,"document.getElementById('batchTitle').textContent==='合成"+engine+"'")
                    key=evaluate(send,"location.hash.slice(1)")
                    created,_=plan.read(app,key)
                    st.check(len(created["tasks"])==2 and created["spec"]["flights"]==["standard"] and
                             created["spec"]["engine"]==engine and created["spec"]["adaptive"]==(engine=="gpu")
                             and created["spec"]["threads"]==(4 if engine=="cpu" else 16)
                             and all("flight" not in plan.cfg_for(created,t) for t in created["tasks"]),
                             "兼容任务登记参数错误。")
                st.check(not app.history and not starts,"登记后不应自动启动。")
                history_check(send,app,batch["spec"],starts,"pair",["standard","woodcock"])
                history_check(send,app,batch["spec"],starts,"gpu",["hybrid","grouped"])
                st.check(len(starts)==2 and not app.history,"历史操作次数错误。")
                print("PASS",width,"8 fixed GPU, 2 CPU, 2 adaptive GPU, 2 legacy comparisons, no transport",flush=True)
        finally:
            service.shutdown()
            worker.join()


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--width",type=int,default=1440)
    parser.add_argument("--screenshot",type=Path)
    args=parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="lattice-experiment-",ignore_cleanup_errors=True) as tmp:
        run(Path(tmp),args.width,args.screenshot)
