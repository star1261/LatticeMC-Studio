"""Render a deterministic, synthetic report without opening an external URL."""
import os
from pathlib import Path
import sys
import tempfile
import time
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parent))
from report_compare_test import browser, create, fixture, INIT, study_report


@unittest.skipUnless(os.environ.get("LATTICE_TEST_BROWSER"),"Set LATTICE_TEST_BROWSER for Chromium")
class RegionalReport(unittest.TestCase):
    def test_distinguish_budget_from_success(self):
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
            base=Path(tmp)
            case=create(base,attach=False)
            root=base/"probe"
            rec=fixture(case,root,"gpu").record
            rec["config"]["adaptive"]=True
            s=rec["status"]
            # Presentation-only fixture. Its three rows exercise relative,
            # near-zero absolute and unresolved denominator displays.
            groups=[
                dict(metric="valley",arm="gpu",count=4,remaining=1,
                     worst=dict(id="1–4",direction="Y",mode="pct",error=2.2,guard=4.1,goal=3.)),
                dict(metric="shell",arm="gpu",count=3,remaining=0,
                     worst=dict(id="3",direction=None,mode="abs",error=1e-9,guard=1e-8,goal=1e-7)),
                dict(metric="pvdr",arm="gpu",count=4,remaining=1,
                     worst=dict(id="1–4",direction="Y",mode="pct",error=None,guard=None,goal=3.))]
            s.update(met=False,streak=3,pending=[],segments=40,
                regional=dict(schema="regional-v1",budget=40,streak=0,required=3,legacy_met=True,
                              reason="本次预算结束",summary=groups,checks=[
                                  dict(segments=n,legacy_met=True,remaining=2,total=11,reason="证据不足",streak=0)
                                  for n in (20,30,40)]))
            html=root/"budget.html"
            html.write_bytes(study_report.make(root,case.parent,rec))
            with browser.browser(os.environ["LATTICE_TEST_BROWSER"],base,1280,850) as send:
                send("Page.enable")
                send("Page.addScriptToEvaluateOnNewDocument",source=INIT)
                send("Page.navigate",url=html.as_uri())
                end=time.monotonic()+15
                while not browser.evaluate(send,"location.href==="+repr(html.as_uri())+
                                                   " && document.readyState==='complete'"):
                    self.assertLess(time.monotonic(),end)
                    time.sleep(.05)
                browser.evaluate(send,r"""(async()=>{
                  await waitFor(()=>document.body.dataset.ready&&qa('.pane').length===3,'three views');
                  ensure($('stop').textContent.includes('未满足')&&$('stop').classList.contains('warn'),'upper limit');
                  ensure($('decision').textContent.includes('40 / 40')&&$('decision').textContent.includes('0 / 3'),'checks');
                  ensure(!$('regionalResult').hidden&&$('pending').hidden,'regional section');
                  const rows=qa('#regionalSummary tbody tr');
                  ensure(rows.length===3&&rows[0].innerText.includes('Y · 1–4'),'direction');
                  ensure(!rows[0].cells[4].classList.contains('warn')&&rows[0].cells[5].classList.contains('warn'),'guard');
                  ensure(rows[1].innerText.includes('µGy')&&rows[2].cells[4].innerText==='—','units and undefined ratios');
                  $('regionalHistory').open=true;
                  ensure(qa('#regionalChecks tbody tr').length===3&&!errors.length&&!$('problem').textContent,'history');
                  ensure(document.body.scrollWidth<=window.innerWidth,'overflow');
                })()""")


if __name__=="__main__":unittest.main()
