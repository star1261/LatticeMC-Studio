"""Optional loopback checks for synthetic results produced by integration_scoring.

Requires LATTICE_TEST_BROWSER pointing to Chrome or Edge. The stored report
is verified, never edited. Only the test server's in-memory response drops
embedded slices to exercise actual HTTP requests and their origin checks.
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import re
from types import SimpleNamespace
import time
import sys
import tempfile
import threading
import urllib.request
import zlib

import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
import records
import server
import settings as st
import ct_view_browser as web
from integration_scoring import TRIALS

SCRIPT=b"""<script>
(async()=>{
  const tick=()=>new Promise(ok=>setTimeout(ok,65));
  const ready=()=>Number(document.body.dataset.ready||0);
  const text=id=>document.getElementById(id).textContent;
  for(let j=0;j<32&&!ready();++j)await tick();
  const first=ready();
  let completed=0;
  for(const node of document.querySelectorAll('.pane input')){
    const old=ready();
    const next=+node.value===0?+node.max:0;
    node.value=next;node.oninput();
    for(let j=0;j<28&&ready()===old;++j)await tick();
    // Request invalidation and paint both advance the token. Check
    // the actual displayed slice instead of treating it as a counter.
    const label=node.parentNode.querySelector('span').textContent;
    if(ready()>old&&label.startsWith((next+1)+' / ')&&!text('problem'))completed++;
  }
  const valid=first>0&&completed===3&&!text('problem')&&text('readout').includes('LPS')&&
      document.querySelectorAll('#organs tbody tr').length>0;
  document.title=valid?'passed':'failed '+[first,ready(),completed,text('problem'),text('readout'),
      document.querySelectorAll('#organs tbody tr').length].join(' / ');
})()
</script>"""


class TestHandler(server.Handler):
    def output(self,body,mime,code=200,*,report=False):
        if report:
            def drop(m):
                data=json.loads(m[2])
                data["data"]={}
                return m[1]+json.dumps(data).encode("ascii")+m[3]
            body,n=re.subn(rb'(<script id="frames" type="application/json">)(.*?)(</script>)',
                           drop,body,count=1)
            st.check(n==1,"未找到可替换的内嵌切片。")
            body=body.replace(b"</body>",SCRIPT+b"</body>")
        return super().output(body,mime,code,report=report)


def check_online(root,name,browser):
    item=st.read(root/(name+".json"))
    job=records.folder(root/"results",item["job"])
    cfg=st.read(job/"request.json")
    cases=root/"cases"
    mock=SimpleNamespace(cases=cases,completed=lambda key:records.folder(root/"results",key),
                         tick=lambda:None,case=lambda key:records.case_entry(cases,key))
    with server.LocalServer(mock) as service:
        service.RequestHandlerClass=TestHandler
        worker=threading.Thread(target=service.serve_forever,daemon=True)
        worker.start()
        try:
            prefix=service.url+"results/"+job.name+"/"
            fields=dict(engine=cfg["engine"],case_id=cfg["case_id"],
                        dose_grid=cfg["scoring"]["grid"],config=cfg)
            request=urllib.request.Request(service.url+"api/grid-preview",data=st.canonical(fields),
                headers={"X-Lattice":"1","Content-Type":"application/json","Origin":service.origin})
            with urllib.request.urlopen(request,timeout=20) as reply:
                preview=json.load(reply)
            st.check(preview["scoring"]["stored_cells"]==item["kept"],"预估选择的体素数量异常。")
            shape=tuple(preview["grid"]["shape"])
            for axis,a in (("xy",2),("xz",1),("yz",0)):
                k=shape[a]-1
                url=prefix+"plane/raw-"+axis+"/"+str(k)
                request=urllib.request.Request(url,headers={"X-Lattice":"1"})
                with urllib.request.urlopen(request,timeout=20) as reply:raw=zlib.decompress(reply.read())
                for i,arm in enumerate(st.modes(cfg),1):
                    dose=np.memmap(job/(arm+".f32"),mode="r",dtype="<f4",shape=shape)
                    plane=dose.take(k,axis=a).T
                    if a!=2:plane=plane[::-1]
                    st.check(raw[i*plane.nbytes:(i+1)*plane.nbytes]==plane.tobytes(),
                             "原始剂量图末端切片有误。")
            # With --virtual-time-budget Chromium can advance setTimeout
            # without dispatching the viewer's pending animation frames.
            with tempfile.TemporaryDirectory(prefix="lattice-online-",ignore_cleanup_errors=True) as temp:
                with web.browser(browser,Path(temp),1366,950) as send:
                    send("Page.navigate",url=prefix+"report.html")
                    deadline=time.monotonic()+35
                    while time.monotonic()<deadline:
                        title=web.evaluate(send,"document.title")
                        if title=="passed" or title.startswith("failed "):break
                        time.sleep(.05)
                    st.check(title=="passed","在线报告联动异常。"+title)
            print("PASS",name,job.name,flush=True)
        finally:
            service.shutdown()
            worker.join()
            service.view.images=None


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory",type=Path)
    parser.add_argument("--trials",nargs="+",choices=TRIALS,default=list(TRIALS))
    args=parser.parse_args()
    for name in args.trials:check_online(args.directory.resolve(),name,os.environ["LATTICE_TEST_BROWSER"])
