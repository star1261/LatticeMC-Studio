"""Smoke test the packaged service in an empty, explicit, disposable data directory."""
from __future__ import annotations
from contextlib import contextmanager
import json
from pathlib import Path
import re
import subprocess
import tempfile
import time
from urllib.error import HTTPError
from urllib.request import Request, ProxyHandler, build_opener

from .workspace import record, require

URL = re.compile(r"http://127\.0\.0\.1:[0-9]{2,5}/[A-Za-z0-9_-]{43}/")


@contextmanager
def service(app, private, flags):
    cmd = [app/"LatticeMC Studio.exe","--no-browser","--data",private,*flags]
    session = private/".studio-session"
    require(not session.exists(), "Test folder in use")
    options = dict(cwd=app,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL,
                   stdin=subprocess.DEVNULL,creationflags=subprocess.CREATE_NO_WINDOW)
    proc = subprocess.Popen(cmd,**options)
    url = None
    client = build_opener(ProxyHandler({}))
    def request(path, post=False, foreign=False):
        origin = "http://localhost:8081" if foreign else "http://"+url.split("/",3)[2]
        headers = {"Origin":origin,"X-Lattice":"1","Content-Type":"application/json"}
        req = Request(url+path,data=b"{}" if post else None,headers=headers)
        with client.open(req,timeout=30) as res:
            return res.read()
    try:
        for _ in range(610):
            if proc.poll() is not None:
                raise RuntimeError("Desktop service exited before ready")
            if session.is_file():
                candidate = session.read_text("ascii")
                if URL.fullmatch(candidate):
                    url = candidate
                    break
            time.sleep(.1)
        require(url, "Local session timeout")
        yield (request,cmd,options,url)
    finally:
        if proc.poll() is None and url and session.is_file() and session.read_text("ascii")==url:
            request("api/quit",True)
        require(proc.wait(timeout=45)==0 and not session.exists(),"Isolated service did not close cleanly")


def check(app,out,mode):
    flags = {"viewer":["--viewer"],"cpu":["--gpu","95"],"auto":[]}[mode]
    with tempfile.TemporaryDirectory(dir=out/"tmp",prefix="试验 数据-") as path:
        data = Path(path)/"data"
        with service(app,data,flags) as (request,cmd,options,url):
            s = json.loads(request("api/state"))
            require(not s["running"] and not s["history"] and not s["cases"],"Expected empty profile")
            html = request("")
            assets = set(re.findall(rb'(?:href|src)="([^"/#]+[.](?:css|js))"', html))
            require(b"LatticeMC Studio" in html and assets,"Home page not loaded")
            for asset in assets:
                require(len(request(asset.decode("ascii")))>60,"Missing home asset")
            try:
                request("api/doctor",True,True)
            except HTTPError as e:
                require(e.code==403,"Unexpected origin check response")
                e.close()
            else:
                raise RuntimeError("Foreign request was accepted")
            until = time.monotonic()+250
            while True:
                env = json.loads(request("api/state"))["environment"]
                if env["state"] not in ("checking","waiting"):
                    break
                require(time.monotonic()<until,"Environment timeout")
                time.sleep(.4)
            cpu,gpu = bool(env.get("cpu")),bool(env.get("gpu"))
            if mode=="viewer":
                require(not cpu and not gpu,"Viewer must not enable compute")
            else:
                require(cpu and env["state"]=="ready","CPU did not become ready")
                if mode=="cpu":
                    require(not gpu,"Unavailable GPU did not fall back")
            other = subprocess.run(cmd,timeout=40,**options)
            require(other.returncode==0 and (data/".studio-session").read_text("ascii")==url,
                    "Re-entry changed the running session")
            receipt = {"cpu":cpu,"gpu":gpu,"assets":len(assets),"mode":mode}
        with service(app,data,flags) as (request,_,_,new_url):
            require(new_url!=url and not json.loads(request("api/state"))["history"],
                    "Failed to restart cleanly")
        return receipt


def run(app,out):
    rows=[]
    for mode in ("viewer","cpu","auto"):
        r=check(app,out,mode)
        print("Startup",r,flush=True)
        rows.append(r)
    record(out/"verify/startup.json",rows)
