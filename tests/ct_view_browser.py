"""Local Chromium smoke/scroll check. By default only a generated phantom is used."""
from __future__ import annotations

import argparse
from contextlib import contextmanager
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time
from urllib.request import build_opener, ProxyHandler

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import ct_viewer


def phantom():
    z, y, x = np.ogrid[-50:51, -256:256, -256:256]
    r = (x/205)**2 + (y/135)**2 + (z/65)**2
    data = np.rint(x*.6+y*.15+3*z).astype("<i2")
    data[r > .85] = -120
    data[r > 1] = -1000
    data[((abs(x)-113)/29)**2 + ((y-34)/49)**2 + (z/38)**2 < 1] = 255
    view = ct_viewer.Volume(data, [.876953125, .876953125, 3.], [-225., -225., -150.], "", "dicom")
    for name, dx, dy, a, b, c in [("CTV",22,5,53,38,19), ("PTV",22,5,62,46,21),
                                  ("膀胱",10,-56,48,32,14), ("直肠",0,53,32,21,17),
                                  ("左股骨",113,34,29,49,38), ("右股骨",-113,34,29,49,38)]:
        view.roi(name, ((x-dx)/a)**2+((y-dy)/b)**2+(z/c)**2 <= 1)
    return view


@contextmanager
def browser(exe, directory, width, height, *, software=False):
    import websocket  # optional websocket-client, test only

    profile = directory / "isolated"
    proc = subprocess.Popen([exe, "--headless=new", *(["--disable-gpu"] if software else []), "--no-first-run", "--disable-background-networking",
                             "--no-default-browser-check", "--disable-extensions", "--disable-sync",
                             "--user-data-dir="+str(profile), f"--window-size={width},{height}",
                             "--remote-debugging-address=127.0.0.1", "--remote-debugging-port=0", "about:blank"],
                            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                            creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
    ws = None
    try:
        port_file = profile / "DevToolsActivePort"
        deadline = time.monotonic()+15
        while not port_file.exists():
            if time.monotonic() > deadline or proc.poll() is not None:
                raise RuntimeError("Chrome did not start")
            time.sleep(.05)
        port = int(port_file.read_text().splitlines()[0])
        opener = build_opener(ProxyHandler({}))
        with opener.open(f"http://127.0.0.1:{port}/json/list", timeout=5) as response:
            targets = json.load(response)
        page = next(t for t in targets if t["type"] == "page" and t["url"] == "about:blank")
        ws = websocket.create_connection(page["webSocketDebuggerUrl"], timeout=30, suppress_origin=True)
        count = 0

        def send(method, **params):
            nonlocal count
            count += 1
            ws.send(json.dumps(dict(id=count, method=method, params=params)))
            while True:
                reply = json.loads(ws.recv())
                if reply.get("id") == count:
                    if "error" in reply:
                        raise RuntimeError("Browser command failed: "+method)
                    return reply["result"]

        yield send
    finally:
        if ws:
            try:
                ws.send(json.dumps(dict(id=99999, method="Browser.close")))
                ws.close(timeout=1)
            except OSError:
                pass
        try:
            proc.wait(timeout=4)
        except subprocess.TimeoutExpired:
            proc.terminate()
            proc.wait(timeout=5)


def evaluate(send, expr):
    res = send("Runtime.evaluate", expression=expr, awaitPromise=True, returnByValue=True)
    if "exceptionDetails" in res:
        # Chromium may report a rejected Promise or a navigation exception
        # without a result description. Keep the original browser diagnosis.
        details=res["exceptionDetails"]
        result=res.get("result",{})
        exc=details.get("exception",{})
        msg=(result.get("description") or exc.get("description") or result.get("value")
             or exc.get("value") or details.get("text") or "Browser evaluation failed")
        raise ValueError(str(msg)[:480])
    return res["result"].get("value")


def open_view(send, path):
    send("Page.navigate", url=path.as_uri())
    deadline = time.monotonic() + 35
    while time.monotonic() < deadline:
        status = evaluate(send, "document.body?.dataset.ready")
        if status == "true":
            return
        if status == "error":
            raise ValueError(evaluate(send, "document.querySelector('#loading span').textContent"))
        time.sleep(.05)
    raise TimeoutError("CT not ready")

SCENARIO = r"""
(async (synthetic)=>{
  const $=s=>document.querySelector(s), all=s=>Array.from(document.querySelectorAll(s));
  const wait=()=>new Promise(ok=>requestAnimationFrame(ok));
  const check=(cond,what)=>{if (!cond) throw Error(what);};
  const view=all('article'), range=all('input[type=range]');
  const meta=JSON.parse($('#volume').textContent);
  const wheel=(i,dy,ctrl=false)=>{
    const c=view[i].querySelector('canvas'),box=c.getBoundingClientRect();
    c.dispatchEvent(new WheelEvent('wheel',{bubbles:true,cancelable:true,deltaY:dy,ctrlKey:ctrl,
        clientX:box.x+box.width/2,clientY:box.y+box.height/2}));
  };
  const indices=()=>view.map(v=>+v.dataset.index);
  const start=indices();
  const synced=()=>{
    for (const [i,p] of view.entries()) {
      const k=+p.dataset.index, n=meta.shape[2-i];
      check(k>=0 && k<n && +range[i].value===k+1, 'index');
      check(p.querySelector('.counter').textContent===(k+1)+' / '+n,'label');
      const mm=meta.levels && !i ? meta.levels[k] : meta.first[2-i]+k*meta.spacing[2-i];
      check(p.querySelector('.position').textContent==='ZYX'[i]+'  '+(+mm.toFixed(3))+' mm','position');
    }
    if (synthetic) {
      const [z,y,x]=indices();
      const expected=(x-256)*.6+(y-256)*.15+3*(z-50);
      check(Math.abs(+$('#value').textContent-expected)<=.501,'value');
    }
  };
  const initial=$('#value').textContent;
  check(meta.rois.length===6,'ROI count');
  check(!meta.unit && $('#unit').textContent.includes('单位未标'),'missing unit');
  check(document.documentElement.scrollWidth<=innerWidth,'viewport');
  for (const p of view) check(p.clientHeight>80 && p.clientWidth>120,'canvas size');
  await wait(); await wait();
  synced();
  const times=[];
  for (let i=0;i<3;i++){
    const dist=Math.min(start[i],meta.shape[2-i]-1-start[i],i===0?32:10);
    for(const sign of [-1,1,1,-1]) for (let j=0;j<dist;j++){
      const k=indices()[i];
      const before=performance.now();
      wheel(i,sign*100);
      await wait();
      times.push(performance.now()-before);
      check(indices()[i]===k-sign,'lagged wheel');
      for (let q=0;q<3;q++) if (q!==i) check(indices()[q]===start[q],'wrong plane');
      synced();
    }
  }
  for(let j=0;j<18;j++)wheel(0,-100);
  for(let j=0;j<15;j++)wheel(0,100);
  await wait();check(indices()[0]===start[0]+3,'burst');synced();
  for(let j=0;j<3;j++)wheel(0,100);
  await wait();
  check($('#value').textContent===initial,'round trip');
  const fingerprints=()=>Promise.all(all('canvas').map(async c=>{
    const pixels=c.getContext('2d').getImageData(0,0,c.width,c.height).data;
    return new Uint8Array(await crypto.subtle.digest('SHA-256',pixels)).join(',');
  }));
  const smooth=await fingerprints();
  check($('#smooth').getAttribute('aria-pressed')==='true','default contours');
  $('#voxel').click();await wait();
  const voxel=await fingerprints();
  check(smooth[0]===voxel[0] && smooth[1]!==voxel[1] && smooth[2]!==voxel[2],'only reconstructed views should change');
  document.dispatchEvent(new KeyboardEvent('keydown',{key:'s'}));await wait();
  check((await fingerprints()).join()===smooth.join() && indices().join()===start.join(),'reversible contour display');
  const canvas=$('canvas'),ctx=canvas.getContext('2d');
  function sample() {
    const w=canvas.width,h=canvas.height;
    return ctx.getImageData(Math.floor(w/2),Math.floor(h/2),1,1).data[0];
  }
  const px=sample();
  if (synthetic) check(Math.abs(px-102)<=2,'gray mapping');
  $('#presets button:nth-child(3)').click(); await wait();
  check($('#wl').value==='-600' && $('#ww').value==='1500','window');
  if (synthetic) check(Math.abs(sample()-230)<=2,'adjusted mapping');
  wheel(0,-100,true); await wait();
  check(parseInt($('.zoom').textContent)>100,'zoom');
  $('#toggleAll').click(); await wait();
  check(all('#roiList input:checked').length===6,'all masks');
  $('#toggleAll').click();await wait();
  check(all('#roiList input:checked').length===0,'hide masks');
  $('#roiList button').click();await wait();
  check(all('#roiList input:checked').length===1,'locate mask');
  $('.maximize').click();await wait();
  check(all('article[hidden]').length===2,'single');
  $('#layoutBtn').click();await wait();
  check(!all('article[hidden]').length,'restore');
  $('#resetBtn').click();await wait();
  check(indices().join()===start.join() && $('.zoom').textContent==='100%','reset');
  check(performance.getEntriesByType('resource').length===0,'external load');
  times.sort((a,b)=>a-b);
  const quantile=q=>+times[Math.floor(times.length*q)].toFixed(2);
  return {frames:times.length,median_ms:quantile(.5),p95_ms:quantile(.95),max_ms:quantile(.999),
          over33_ms:times.filter(v=>v>33.5).length};
})
"""

def interactions(send):
    mid = evaluate(send, """(()=>{const box=document.querySelector('canvas').getBoundingClientRect();
            return {x:box.left+box.width/2,y:box.top+box.height/2};})()""")

    def drag(button, dx, dy):
        send("Input.dispatchMouseEvent", type="mousePressed", **mid, button=button, clickCount=1)
        send("Input.dispatchMouseEvent", type="mouseMoved", x=mid["x"]+dx, y=mid["y"]+dy,
             button=button, buttons={"left":1,"middle":4,"right":2}[button])
        send("Input.dispatchMouseEvent", type="mouseReleased", x=mid["x"]+dx, y=mid["y"]+dy,
             button=button, clickCount=1)
        evaluate(send, "new Promise(ok=>requestAnimationFrame(()=>ok(true)))")

    drag("left", 43, 20)
    if not evaluate(send, """[...document.querySelectorAll('article')].slice(1)
        .every(p=>+p.dataset.index>256)"""):
        raise ValueError("crosshair")
    before = evaluate(send, "document.querySelector('.vertical').style.transform")
    drag("middle", -21, 13)
    if evaluate(send, "document.querySelector('.vertical').style.transform") == before:
        raise ValueError("pan")
    drag("right", 24, -21)
    if not evaluate(send, "+document.querySelector('#ww').value>400 && +document.querySelector('#wl').value>40"):
        raise ValueError("drag window")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--chrome", default=os.environ.get("LATTICE_TEST_BROWSER"), required=False)
    parser.add_argument("--width", type=int, default=1460)
    parser.add_argument("--height", type=int, default=900)
    args = parser.parse_args()
    if not args.chrome:
        parser.error("set LATTICE_TEST_BROWSER or --chrome")
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
        root = Path(tmp)
        path = root / "phantom.html"
        with path.open("wb") as f:
            phantom().write(f)
        with browser(args.chrome, root, args.width, args.height) as send:
            open_view(send, path)
            result = evaluate(send, SCENARIO+"(true)")
            interactions(send)
            print(json.dumps(result))


if __name__ == "__main__":
    main()
