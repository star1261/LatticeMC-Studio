"""Two synthetic CTs for the review selector. CPU-only, no archives or simulation."""
from __future__ import annotations

import os
from pathlib import Path
import tempfile
import threading
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

from review_online import READY, browser, evaluate, server, st, wait
import review_data
import review_planes
import study_regions

A = "20250101-120000-00000001"
B = "20250101-120000-00000002"
C = "20250101-120100-00000003"
MISSING = "20250101-130000-00000004"


class MemoryStudy(review_data.Study):
    """Supply only the arrays and metadata normally obtained from a verified receipt."""
    def __init__(self, key, case, engine, seed):
        self.root = Path(key)
        self.case = self.case_sha = case
        self.digest = key[-1] * 64
        self.native = self.shape = (8, 8, 8)
        self.center = np.zeros(3)
        bounds = [[-4, 4]] * 3
        self.spec = dict(shape=list(self.shape), spacing_mm=[1]*3, bounds_rel_mm=bounds, center_rel_mm=[0]*3)
        self.g = dict(self.spec, half_mm=[4]*3, center_mm=[0]*3, bounds_mm=bounds)
        self.edges, self.axes = study_regions.cell_axes(self.spec)
        self.scan = np.zeros(self.shape, dtype="<i2")
        self.cfg = dict(st.BASE, engine=engine, seed=seed, case_id=case, phantom="case", long_run=True,
                        layout="custom", scoring=dict(grid=dict(spacing_mm="native"),storage="standard"))
        self.dose = {arm:np.full(self.shape, 1., dtype="<f4") for arm in st.modes(self.cfg)}
        devices = {arm:dict(photons=st.photons_per_packet(self.cfg["points"])*self.cfg["packets"],
                            blocks=4, dose_max=1.) for arm in self.dose}
        self.record = dict(config=self.cfg, devices=devices, storage="standard", units="test")
        self.cores = []
        self.rois = {0:dict(index=0, label="GTV", role="target_union", state="unscored",
                            cells=0, grams=0., volume_ml=0.)}

    def mask(self, index):
        assert index == 0
        return np.zeros(64,dtype="u1")


def check(send, url, app):
    def js(expression):
        return evaluate(send,expression)

    send("Page.enable")
    send("Page.addScriptToEvaluateOnNewDocument", source="""
      window.failures=[];window.ops=[];
      window.addEventListener('error',e=>failures.push(e.message));
      window.addEventListener('unhandledrejection',e=>failures.push(String(e.reason)));
      window.byId=k=>document.getElementById(k);
      window.change=(k,v)=>{byId(k).value=v;byId(k).dispatchEvent(new Event('change'))};
      const originalFetch=window.fetch;
      window.fetch=(url,init)=>{
        if(String(url)==='api/review')ops.push(JSON.parse(init.body));
        return originalFetch(url,init);
      };
      window.picks=()=>ops.filter(x=>x.op==='open').at(-1)?.picks;
    """)
    send("Page.navigate",url=url+"review.html")
    catalog = "!byId('catalog').hidden&&byId('workspace').hidden&&!byId('a').value&&byId('b').disabled"
    wait(send,catalog)
    assert js("ops.length===1&&ops[0].op==='list'&&byId('catalogRows').children.length===4")
    for w in (1440, 768, 320, 1440):
        send("Emulation.setDeviceMetricsOverride",width=w,height=900,deviceScaleFactor=1,mobile=False)
        assert js("document.documentElement.scrollWidth<=innerWidth+1")
    js("ops.length=0;location.hash='"+MISSING+"'")
    wait(send,catalog+"&&byId('status').textContent.includes('失效')")
    assert js("ops.length===1&&ops[0].op==='list'")
    js("ops.length=0;location.hash='"+A+"'")
    wait(send)
    assert js("picks()")==[dict(id=A,arm="gpu")]
    assert js("location.hash")=="#"+A
    assert js("byId('case').value==='ctfirst'&&byId('b').options.length===3")
    assert js("byId('a').title.includes('12345')&&byId('a').title.includes('00000001')")
    js("change('b', [...byId('b').options].find(x=>x.text.includes('00000002')).value)")
    wait(send,READY+"&&picks().length===2")
    pair = [dict(id=A,arm="gpu"),dict(id=B,arm="gpu")]
    assert js("picks()")==pair
    js("ops.length=0;byId('refresh').click()")
    wait(send,READY+"&&picks()?.length===2")
    assert js("picks()")==pair
    js("byId('swap').click()")
    wait(send,READY+"&&picks()[0].id==='"+B+"'")
    assert js("picks()")==pair[::-1]
    js("ops.length=0;change('a','')")
    wait(send,catalog)
    assert js("!location.hash&&ops.length===0")
    js("ops.length=0;change('case','ctother')")
    wait(send,catalog)
    assert js("ops.length===0&&byId('catalogRows').children.length===1")
    js("change('a',byId('a').options[1].value)")
    wait(send)
    assert js("picks()")==[dict(id=C,arm="gpu")]
    with app.lock:
        app.history=[j for j in app.history if j["id"]!=C]
    js("ops.length=0;byId('refresh').click()")
    wait(send,catalog+"&&byId('status').textContent.includes('失效')")
    assert js("ops.length===1&&ops[0].op==='list'")
    js("byId('catalogRows').querySelector('[data-arm=cpu]').click()")
    wait(send)
    assert js("picks()")==[dict(id=A,arm="cpu")]
    assert js("location.hash")=="#"+A+"/cpu"
    js("ops.length=0;location.hash='"+B+"/cpu'")
    wait(send,catalog+"&&byId('status').textContent.includes('失效')")
    assert js("ops.length===1&&ops[0].op==='list'")
    js("ops.length=0;location.hash='"+A+"/cpu'")
    wait(send)
    assert js("picks()")==[dict(id=A,arm="cpu")]
    js("change('b',[...byId('b').options].find(x=>x.text.includes('00000001')).value)")
    wait(send,READY+"&&picks().length===2")
    assert js("picks()")==[dict(id=A,arm="cpu"),dict(id=A,arm="gpu")]
    with app.lock:
        app.history=[j for j in app.history if j["id"]!=A]
    js("ops.length=0;byId('refresh').click()")
    wait(send,catalog+"&&byId('status').textContent.includes('失效')")
    assert js("ops.length===1&&ops[0].op==='list'&&!failures.length")
    print("PASS review catalog, stale bookmarks, pair, swap, reload, two cases and CPU/GPU arms")


def main():
    studies = {C:MemoryStudy(C,"ctother","gpu",12347), B:MemoryStudy(B,"ctfirst","gpu",12346),
               A:MemoryStudy(A,"ctfirst","pair",12345)}
    app = SimpleNamespace(lock=threading.Lock(),tick=lambda:None,
        history=[dict(id=k,state="complete",config=s.cfg) for k,s in studies.items()])
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp,server.LocalServer(app) as service:
        service.review.study=studies.__getitem__
        service.review.unchanged=lambda study:None
        worker=threading.Thread(target=service.serve_forever,daemon=True)
        worker.start()
        try:
            with patch.object(review_planes,"MAX_WIDTH",64), browser(
                    os.environ["LATTICE_TEST_BROWSER"], Path(tmp), 1440, 900, software=True) as send:
                check(send,service.url,app)
        finally:
            service.shutdown()
            worker.join(10)


if __name__=="__main__":
    main()
