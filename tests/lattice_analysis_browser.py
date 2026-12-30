"""Optional isolated Chrome regression for the offline report. No accelerator needed."""
from __future__ import annotations

import argparse
import base64
import json
from pathlib import Path
import subprocess
import tempfile
import time
from unittest.mock import patch

import ct_view_browser as chrome
from lattice_analysis_test import PORTIONS, la, write_fixture


def load(send, report_path):
    send("Page.navigate", url=report_path.resolve().as_uri())
    deadline = time.monotonic()+15
    while time.monotonic() < deadline:
        if chrome.evaluate(send, "location.href") == report_path.resolve().as_uri():
            state = chrome.evaluate(send, "document.querySelector('#load')?.hidden")
            if state:
                return
        time.sleep(.04)
    raise ValueError(chrome.evaluate(send, "document.querySelector('#loadMessage')?.textContent"))


def test(exe, working, stats=None, screenshots=None):
    work = Path(working)
    empty = write_fixture(work/"single", single=True)
    zero = PORTIONS.copy()
    zero[6] = 0.
    undefined = write_fixture(work/"zero", curve=zero)
    reports = {"single":la.analyze(empty), "zero":la.analyze(undefined),
               "few":la.analyze(write_fixture(work/"few"), draws=100)}
    if stats:
        for key in ("paired","grouped"):
            path = stats/key/"lattice.json"
            if not path.exists():
                path = stats/(key+"-statistics.json")
            reports[key] = json.loads(path.read_bytes())
    else:
        cpu = write_fixture(work/"cpu", arm="cpu")
        gpu = write_fixture(work/"gpu")
        reports["paired"] = la.analyze(gpu,reference=cpu,draws=100)
        reports["grouped"] = la.analyze(gpu,draws=100)
    if screenshots:
        screenshots.mkdir(parents=True)

    popen = subprocess.Popen

    def software(cmd, **kwargs):
        return popen([cmd[0],"--disable-gpu","--disable-gpu-compositing",*cmd[1:]],**kwargs)

    with patch.object(subprocess, "Popen", side_effect=software), \
            chrome.browser(str(exe), work, 1400, 1050) as send:
        for name, result in reports.items():
            width,height = (390,844) if name in ("single","grouped") else (1400,1050)
            send("Emulation.setDeviceMetricsOverride",width=width,height=height,
                 deviceScaleFactor=1,mobile=False)
            file = work/(name+".html")
            file.write_bytes(la.html(result))
            load(send, file)
            state = chrome.evaluate(send, """(()=>{
              const $=s=>document.getElementById(s);
              return {width:document.body.scrollWidth, viewport:window.innerWidth,
                empty:$('empty').hidden?'':$('empty').textContent, info:$('stability').textContent,
                widths:[...$('metrics').querySelectorAll('tbody tr:nth-child(3) td')].map(n=>n.textContent),
                warning:$('tableNote').textContent,
                groups:$('directions').children.length, curves:$('curve').querySelectorAll('polyline').length,
                medians:[...$('directions').querySelectorAll('strong')].map(node=>node.textContent)};
            })()""")
            assert state["width"]<=state["viewport"], state
            if screenshots:
                data = send("Page.captureScreenshot", format="png")["data"]
                with (screenshots/(name+".png")).open("xb") as f:
                    f.write(base64.b64decode(data))
            if name=="single":
                assert "只有一颗" in state["empty"] and state["groups"]==0, state
            elif name=="zero":
                assert "剂量为零" in state["info"] and state["widths"][1]=="—", state
                assert "无法估计" in state["info"]
            else:
                if name=="few":
                    assert "探索" in state["info"] and "探索" in state["warning"], state
                    assert state["widths"][1]=="0.00%", state
                assert state["curves"] == len(result["arms"]), state
                assert state["groups"] == len(result["directions"]), state
                assert len(state["medians"])==state["groups"] and all(x!="—" for x in state["medians"])
                rows = chrome.evaluate(send, """(()=>{
                  const $=s=>document.getElementById(s);
                  $('directions').children[0].click();
                  $('all').click();
                  $('sort').value='repeat';
                  $('sort').dispatchEvent(new Event('change'));
                  $('pairs').tBodies[0].rows[0].cells[0].querySelector('button').click();
                  const before=$('readout').textContent;
                  $('curve').dispatchEvent(new KeyboardEvent('keydown',{key:'ArrowLeft'}));
                  if(before===$('readout').textContent) throw Error('cursor');
                  return $('pairs').tBodies[0].rows.length;
                })()""")
                assert rows==len(result["pairs"]),rows
                for i,arm in enumerate(result["arms"]):
                    order = chrome.evaluate(send, """(()=>{
                      const $=s=>document.getElementById(s);
                      const sel=$('sort');
                      const col=ARM_INDEX===0?3:9;
                      sel.value=ARM_INDEX===0?'width':'cpuWidth';
                      sel.dispatchEvent(new Event('change'));
                      const table=$('pairs');
                      const records=[...table.tBodies[0].rows].map(r=>[r.cells[0].textContent,r.cells[col].textContent]);
                      table.tBodies[0].rows[0].cells[0].querySelector('button').click();
                      const detail=$('metrics').querySelector('tbody tr:nth-child(3)').cells[1+ARM_INDEX];
                      return {records,detail:detail.textContent,
                        arrow:table.tHead.rows[0].cells[col].getAttribute('aria-sort'),
                        header:$('pairTitle').textContent};
                    })()""".replace("ARM_INDEX",str(i)))
                    def key(p):
                        a = p["arms"][arm]
                        rel = max(abs(v-a["pvdr"]) for v in a["intervals"]["pvdr"])/a["pvdr"]*100
                        return -rel,p["a"],p["b"]
                    expect = sorted(result["pairs"],key=key)
                    labels = [f'{p["a"]} – {p["b"]}' for p in expect]
                    assert [r[0] for r in order["records"]]==labels,order
                    assert order["detail"]==order["records"][0][1]==f'{-key(expect[0])[0]:.2f}%'
                    assert order["arrow"]=="descending"
                    assert f'球 {expect[0]["a"]} → 球 {expect[0]["b"]}' in order["header"]
            print("PASS",name,width,height,state["groups"],state["curves"],flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable",type=Path)
    parser.add_argument("--stats",type=Path)
    parser.add_argument("--screenshots",type=Path)
    args=parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="profile-browser-") as directory:
        test(args.executable,directory,args.stats,args.screenshots)

