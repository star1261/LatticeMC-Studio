"""Local release orchestration. No publishing actions or clinical inputs."""
from __future__ import annotations
from pathlib import Path
import json
import os
import shutil
import subprocess

from . import desktop, installer
from .workspace import (ROOT, PACK, child, digest, read_json, record, require,
                        sha, tree)


def inputs(out):
    # Captures all production inputs; excludes scratch, local paths and the QA runner.
    values = {"compatibility":sha(child(out,"verify/source.json"))}
    for folder in ("desktop","installer","packaging","backend/runtime"):
        values.update({folder+"/"+p:v for p,v in tree(child(ROOT,folder)).items()
                       if "__pycache__/" not in p})
    for name in ("desktop","installer","workspace","release","license_sources","notices","relink_clhep"):
        values[name+".py"] = sha(child(ROOT,"tools/"+name+".py"))
    return digest(json.dumps(values,sort_keys=True).encode())


def receipts(out):
    app = read_json(child(out,"verify/desktop.json"))
    setup = read_json(child(out,"verify/setup/build.json"))
    require(app["sha256"]==setup["inputs"]["App"]["sha256"] and
            len(app["files"])==setup["inputs"]["App"]["files"],
            "Desktop and installer receipts do not agree")
    require(setup["inputs"]["Resources"]["sha256"]==
            read_json(PACK/"dependencies.lock.json")[desktop.PHYSICS]["sha256"],
            "Mismatched physics data set")
    return app, setup


def verified_setup(out):
    app, setup = receipts(out)
    index = read_json(child(out,"verify/release.json"))
    require(index["inputs"] == inputs(out) and index["setup"] == setup["sha256"] and
            index["app"]==app["sha256"] and app["source"]==sha(out/"verify/source.json"),
            "Source or release changed. Run studio.py build")
    exe = child(out,"dist/"+installer.SETUP)
    require(exe.is_file() and sha(exe)==setup["sha256"],"Installer digest mismatch")
    return exe


def build(source, out, rebuild=False):
    require(os.name=="nt", "Build the Windows package on Windows x64")
    signature = inputs(out)
    cache = child(out,"verify/release.json")
    if not rebuild and cache.exists() and read_json(cache)["inputs"]==signature:
        exe = verified_setup(out)
        installer.verify(out)
        print(f"Reused verified installer: {exe}",flush=True)
        return exe
    files = desktop.dependencies()
    require(shutil.disk_usage(out).free > 4*1024**3, "At least 4 GiB of free build space is required")
    archive = desktop.build(source,out,files)
    app = read_json(out/"verify/desktop.json")
    require(sha(archive)==app["sha256"], "Staged archive mismatch")
    exe = installer.build(archive,files[desktop.PHYSICS],out)
    installer.verify(out)
    app,setup = receipts(out)
    require(inputs(out)==signature, "Inputs changed during the build. Re-run studio.py build")
    record(cache,{"inputs":signature,"setup":setup["sha256"],"app":app["sha256"]})
    print(f"Local installation package: {exe}",flush=True)
    return exe


def expected_files(out):
    app,setup = receipts(out)
    payload = child(out, "installer/Payload.tsv")
    require(sha(payload)==setup["catalogue_sha256"],"Changed payload inventory")
    result = {}
    for line in payload.read_text("utf8").splitlines():
        tag, checksum, size, key = line.split("\t")
        require(tag in ("App","Resources") and (tag=="Resources")==key.startswith("Physics/")
                and key not in result and int(size)>=0, "Bad payload inventory")
        result[key]=checksum
    require({k:v for k,v in result.items() if not k.startswith("Physics/")}==app["files"],
            "Application inventory differs from installer")
    result["安装助手.exe"]=setup["stub_sha256"]
    result["安装说明.html"]=setup["guide_sha256"]
    return result


def preview(out):
    exe = verified_setup(out)
    setup = read_json(out/"verify/setup/build.json")
    target = child(out, "preview/"+setup["sha256"][:12]+"/LatticeMC-Studio")
    if not target.exists():
        require(shutil.disk_usage(out).free > 2200*1024**2, "Insufficient space for a preview")
        target.parent.mkdir(parents=True,exist_ok=True)
        result = subprocess.run([exe,"--extract",target],cwd=exe.parent,timeout=240,
            capture_output=True,creationflags=getattr(subprocess,"CREATE_NO_WINDOW",0))
        require(result.returncode==0, "Could not extract the preview. Use a short path on a local NTFS drive.")
    wanted = expected_files(out)
    require(tree(target)==wanted, "Preview differs from the installation package. Use a new build directory.")
    desktop.check_app(target)
    record(child(out,"verify/preview.json"),dict(relative=target.relative_to(out).as_posix(),
           files=len(wanted),installer=setup["sha256"]))
    print(f"Verified {len(wanted)} preview files: {target}",flush=True)
    return target

def last_preview(out):
    """Use the last verified build, without reading a multi-GB installer on startup."""
    index = child(out,"verify/preview.json")
    if not index.is_file():
        return None
    meta = read_json(index)
    release = read_json(child(out,"verify/release.json"))
    if meta["installer"] != release["setup"]:
        return None
    app = child(out,meta["relative"])
    require(app == child(out,"preview/"+meta["installer"][:12]+"/LatticeMC-Studio"),
            "Invalid preview location")
    if not app.is_dir():
        return None
    ref = read_json(child(out,"verify/desktop.json"))
    require(ref["sha256"]==release["app"], "Inconsistent launch receipt. Run studio.py verify.")
    # The signed-component and Desktop.sha256 checks continue in the launcher.
    for name in ("LatticeMC Studio.exe","Desktop.sha256", *desktop.COMPONENTS):
        require(sha(child(app,name)) == ref["files"][name], "Preview changed. Run studio.py verify.")
    return app
