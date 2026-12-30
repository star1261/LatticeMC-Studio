"""End-to-end click and readback test for a completed 33-ball synthetic GPU job.

No transport, no access to the desktop's real cases. Pass the fixture root
containing queue-phantom.json and a fast-grouped-N.json result marker.
"""
import argparse
import base64
import json
import os
from pathlib import Path
import sys
import tempfile
import time

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent),str(HERE)]
from ct_view_browser import browser,evaluate
from lattice_web_test import local
import records
import settings as st


def run(root,packets,screen):
    fixture=st.read(root/"queue-phantom.json")
    key=st.read(root/f"fast-grouped-{packets}.json")["job"]
    job=records.folder(root/"results",key)
    req=st.read(job/"request.json")
    st.check(req["case_id"]=="ctsynthetic" and len(req["points"])==33 and
             req["flight"]=="grouped" and req["packets"]==packets and
             fixture["case_sha"]==st.sha(root/"cases"/"ctsynthetic"/"case.json"),
             "请提供已完成的 33 球合成对照。")
    def completed(k):
        st.check(k==key,"无效的核验任务。")
        return job
    with tempfile.TemporaryDirectory() as tmp,local(completed) as s:
        with browser(os.environ["LATTICE_TEST_BROWSER"],Path(tmp),1440,925) as send:
            def resize(w):
                send("Emulation.setDeviceMetricsOverride",width=w,height=925,deviceScaleFactor=1,mobile=False)
            resize(1440)
            send("Page.navigate",url=s.url+"results/"+key+"/lattice.html")
            until=time.monotonic()+120
            while time.monotonic()<until:
                if evaluate(send,"document.querySelector('main')?.hidden===false && !!document.querySelector('#curve svg')"):break
                if evaluate(send,"document.getElementById('retry')?.hidden===false"):
                    raise ValueError(evaluate(send,"document.getElementById('loadMessage').textContent"))
                time.sleep(.1)
            else:raise TimeoutError("分析页未完成载入。")
            if screen:
                screen.write_bytes(base64.b64decode(send("Page.captureScreenshot",format="png")["data"]))
            state=evaluate(send,"""(()=>{
                const q=s=>document.querySelector(s),n=s=>document.querySelectorAll(s).length;
                const before=q('#pairTitle').textContent;
                q('#next').click();
                const next=before!==q('#pairTitle').textContent;
                q('#previous').click();
                const prev=before===q('#pairTitle').textContent;
                if(!q('#all').checked)q('#all').click();
                const directions=n('#directions button');
                const pairs=n('#pairs tbody tr');
                const items=new Set();
                for(const button of document.querySelectorAll('#directions button')){
                    button.click(); items.add(q('#pairTitle').textContent)
                }
                return {next,prev,directions,pairs,distinct:items.size,
                    ready:!q('main').hidden && q('#load').hidden && !q('#export').hidden &&
                        !!q('#csv') && !!q('#json') && !!q('#curve svg') &&
                        document.documentElement.scrollWidth<=innerWidth};
            })()""")
            st.check(state==dict(next=True,prev=True,directions=3,pairs=66,distinct=3,ready=True),
                     "交互断言错误 "+str(state))
            for width in (1000,430):
                resize(width)
                time.sleep(.25)
                st.check(evaluate(send,"document.documentElement.scrollWidth<=innerWidth && document.querySelector('#curve svg').getBoundingClientRect().width>200"),
                         f"{width}px 页面溢出或曲线不可见。")
            print("PASS",json.dumps(state), "1440/1000/430")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("root",type=Path)
    ap.add_argument("--packets",type=int,default=200)
    ap.add_argument("--screen",type=Path)
    args=ap.parse_args()
    run(args.root.resolve(),args.packets,args.screen)
