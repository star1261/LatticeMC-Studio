"""Replay local integration_queue synthetic reports. Never overwrite a published summary."""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
from types import SimpleNamespace
import time
import sys
import tempfile

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE)]
from ct_view_browser import browser, evaluate
import experiment_summary as summary
import experiment_queue as queue
import settings as st


def run(root):
    st.check(st.read(root/"verified.json")["protocol_sha256"] == st.sha(root/"protocol.json"),
             "请使用已验证的合成实验。")
    app = SimpleNamespace(root=root)
    with tempfile.TemporaryDirectory() as td:
        folder = Path(td)
        with browser(os.environ["LATTICE_TEST_BROWSER"], folder, 1366, 920) as send:
            total = 0
            for path in sorted((root/"experiments").glob("*/summary.json")):
                key = path.parent.name
                data = json.loads(queue.document(app,key,"summary.json"))
                st.check({r["case_id"] for r in data["templates"]} <= {"ctblank", "ctdense"},
                         "此检查只接受合成实验。")
                flat = list(summary.flat(data))
                st.check(queue.document(app,key,"summary.csv") == summary.csv_bytes(flat), "CSV 回放不一致。")
                total += len(data["runs"])
                rendered = folder/(key+".html")
                rendered.write_bytes(summary.render(data))
                send("Page.navigate",url=rendered.as_uri())
                until = time.monotonic()+15
                while time.monotonic() < until:
                    if evaluate(send, "location.href.endsWith('"+key+".html') && !!document.querySelector('#resources tbody tr')"):
                        break
                    time.sleep(.08)
                ok = evaluate(send, """(()=>{
                    const metric=document.getElementById("metric");
                    if(!metric)return false;
                    const events=()=>metric.dispatchEvent(new Event("change",{bubbles:true}));
                    const table=document.querySelector("#individual");
                    table.closest("details").open=true;
                    const samples=table.querySelector("tbody")?.innerText.includes("光子");
                    for(const o of metric.options){metric.value=o.value;events();}
                    return samples&&document.querySelector("#resources tbody tr")!=null;
                })()""")
                if not ok:
                    print(evaluate(send,"document.querySelector('#individual').innerText.slice(0,350)"))
                st.check(ok, "回放未能显示光子数和资源表。")
                print("PASS",key,len(data["runs"]),"jobs",len(flat),"CSV rows and report")
            st.check(total == 10, "合成实验任务总数有误。")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    run(parser.parse_args().root.resolve())
