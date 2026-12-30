"""Build the offline Windows app from source plus six digest-pinned inputs."""
from __future__ import annotations

import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import tarfile
import tempfile
import zipfile

from . import notices
from .license_sources import ARCHIVE
from .workspace import (ROOT, PACK, WINDOWS, canonical, check_native_paths, child, digest, profile,
                        read_json, record, release_notice, require, sha, tree, write)

SDK = "microsoft.web.webview2." + WINDOWS["sdk"] + ".nupkg"
WEB_SETUP = "MicrosoftEdgeWebview2Setup.exe"
PHYSICS = "LatticeMC-Physics-Geant4-11.4.3.zip"
PYTHON = "python-win64.zip"
ENGINE = "engine.tar.gz"
NAME = "LatticeMC-Studio-" + WINDOWS["version"] + "-" + WINDOWS["target"]
COMPONENTS = {
    "Microsoft.Web.WebView2.Core.dll": "lib/net462/Microsoft.Web.WebView2.Core.dll",
    "Microsoft.Web.WebView2.WinForms.dll": "lib/net462/Microsoft.Web.WebView2.WinForms.dll",
    "WebView2Loader.dll": "runtimes/win-x64/native/WebView2Loader.dll",
    "ThirdParty/WebView2-LICENSE.txt": "LICENSE.txt",
    "ThirdParty/WebView2-NOTICE.txt": "NOTICE.txt",
}
DESKTOP_SOURCES = ("Base.cs","Preferences.cs","Launcher.cs","Service.cs","Desktop.cs","Window.cs")
RUNTIME_FILES = {"ThirdParty/"+n for n in
                 ("CUDA-12.9.79-LICENSE.txt","README.txt","tcl-license.terms","tk-license.terms")}


def check_engine(path, catalog):
    files = catalog["files"]
    seen = set()
    prefix = catalog["engine"]["root"] + "/"
    with tarfile.open(path, "r|gz") as engine:
        for info in engine:
            name = info.name.removeprefix(prefix)
            require(info.isfile() and info.name.startswith(prefix)
                    and name in files and name not in seen,
                    f"Unexpected engine member: {info.name}")
            stream = engine.extractfile(info)
            with stream:
                data = stream.read()
            require(digest(data) == files[name], f"Engine file changed: {name}")
            check_native_paths(name, data)
            seen.add(name)
    require(seen == files.keys(), "Incomplete engine component list")


def dependencies(root=None):
    folder = canonical(root or os.getenv("LATTICEMC_DEPS") or
                       ROOT.parent/"Dependencies/LatticeMC"/WINDOWS["version"])
    locks = read_json(PACK/"dependencies.lock.json")
    require(set(locks) == {SDK, WEB_SETUP, PHYSICS, PYTHON, ENGINE, ARCHIVE}, "Unexpected dependency set")
    files = {}
    for name, row in locks.items():
        file = child(folder, name)
        require(file.is_file() and file.stat().st_size == row["bytes"] and sha(file) == row["sha256"],
                f"Missing or modified dependency: {file}")
        files[name] = file
    catalog = read_json(PACK/"engine.lock.json")
    require(locks[ENGINE]["sha256"] == catalog["engine"]["sha256"],
            "Packaged engine must match the engine manifest")
    notices.corresponding_source(files[ARCHIVE])
    check_engine(files[ENGINE], catalog)
    return files


def runtime(app, files):
    with zipfile.ZipFile(files[PYTHON]) as z:
        names = z.namelist()
        require(len(names) == len(set(n.casefold() for n in names)) and
                "Desktop/python.exe" in names and RUNTIME_FILES <= set(names),
                "Invalid Windows runtime inventory")
        for name in names:
            require(name.startswith("Desktop/") or name in RUNTIME_FILES,
                    f"Unexpected Windows runtime file: {name}")
            path = child(app,name)
            path.parent.mkdir(exist_ok=True,parents=True)
            with z.open(name) as stream, path.open("xb") as dest:
                shutil.copyfileobj(stream, dest, 1024*1024)
    # The pinned Python image carries historical application notes. Keep all
    # component licences and render current product notices from reviewed sources.
    write(child(app,"ThirdParty/README.txt"), release_notice("ThirdParty-README.txt"))
    with zipfile.ZipFile(files[SDK]) as sdk:
        for name, key in COMPONENTS.items():
            write(child(app,name),sdk.read(key))
    write(child(app,"Runtime/"+WEB_SETUP),files[WEB_SETUP].read_bytes())
    write(child(app,"ThirdParty/"+ARCHIVE),files[ARCHIVE].read_bytes())
    write(child(app,"ThirdParty/"+notices.HELPER),child(ROOT,"tools/"+notices.HELPER).read_bytes())
    (app/"Engine").mkdir()
    shutil.copyfile(files[ENGINE], app/"Engine"/ENGINE)
    require(sha(app/"Engine"/ENGINE) == sha(files[ENGINE]), "Engine copy mismatch")
    write(app/"使用说明.html",(ROOT/"desktop/guide.html").read_bytes())


def identity(app, obj, scripts):
    contents = {"Desktop/"+k:v for k,v in tree(app/"Desktop").items()}
    contents.update({"Studio/"+k:v for k,v in scripts.items()})
    checksums = "".join(f"{h}  {name}\n" for name,h in sorted(contents.items()))
    write(app/"Desktop.sha256",checksums)
    native = [*COMPONENTS, *sorted(RUNTIME_FILES), *notices.EXTRA, "Runtime/"+WEB_SETUP, "使用说明.html"]
    rows = "".join('    {"'+k+'","'+sha(child(app,k))+'"},\n' for k in native)
    write(obj/"Identity.cs",'internal static class BuildIdentity {\n internal const string Desktop="'+
          sha(app/"Desktop.sha256")+'";\n internal static readonly string[,] Native={\n'+rows+' }; \n}\n')


def compile_cs(app, obj, output, probe=False):
    csc = Path(os.environ["SystemRoot"])/"Microsoft.NET/Framework64/v4.0.30319/csc.exe"
    require(csc.is_file() and WINDOWS["platform"]=="x64", "Windows x64 .NET Framework compiler required")
    src = ROOT/"desktop"
    output.parent.mkdir(exist_ok=True, parents=True)
    args = [csc, "/nologo", "/platform:x64","/codepage:65001","/utf8output","/debug-","/optimize+",
            "/warnaserror+", "/out:"+str(output), "/win32icon:"+str(src/"LatticeMC.ico"),
            "/win32manifest:"+str(src/"app.manifest")]
    args += ["/r:"+n+".dll" for n in ("System","System.Core","System.Windows.Forms","System.Drawing",
                                      "System.Net.Http","System.Web.Extensions")]
    args += ["/r:"+str(app/("Microsoft.Web.WebView2."+lib+".dll")) for lib in ("WinForms","Core")]
    if probe:
        args.extend(["/target:exe","/main:UITest","/define:PROBE",ROOT/"tests/desktop/UITest.cs"])
    else:
        args.append("/target:winexe")
    args += [obj/"Identity.cs", *(src/name for name in DESKTOP_SOURCES)]
    subprocess.run(args,cwd=obj,check=True,timeout=70)
    require(output.is_file(),f"Compiler did not produce {output.name}")


def check_app(app):
    for option in ("--check","--check-runtime"):
        result = subprocess.run([app/"LatticeMC Studio.exe",option], cwd=app,
            timeout=90,capture_output=True,creationflags=getattr(subprocess,"CREATE_NO_WINDOW",0))
        if result.returncode == 3 and option == "--check-runtime":
            print("WebView2 runtime not detected. UI testing requires an installed runtime.")
            continue
        message = result.stderr.decode("utf8","replace").strip()[-240:]
        require(result.returncode == 0, f"{option} failed, exit {result.returncode}. {message}")


def archive(app, inventory, dest):
    # List only files in the fresh staging area. No distribution is built by
    # walking a user's installation, runtime profile, results or screenshots.
    with zipfile.ZipFile(dest,"x") as z:
        for name in sorted(inventory):
            f = child(app,name)
            info = zipfile.ZipInfo("LatticeMC-Studio/"+name, (2026,12,29,0,0,0))
            info.create_system = 0
            info.external_attr = 32
            store = f.suffix in (".zip",".gz") or name=="Runtime/"+WEB_SETUP
            info.compress_type = zipfile.ZIP_STORED if store else zipfile.ZIP_DEFLATED
            z.writestr(info,f.read_bytes(),compresslevel=3)
    with zipfile.ZipFile(dest) as z:
        require(len(z.infolist()) == len(inventory), "Archive inventory mismatch")
        for name,expected in inventory.items():
            with z.open("LatticeMC-Studio/"+name) as data:
                require(hashlib.file_digest(data,"sha256").hexdigest()==expected,
                        f"Archive member changed: {name}")


def build(source, out, files):
    """Return the zip for the installer. All staging is disposable."""
    target = child(out, "packages/"+NAME+".zip")
    receipt = child(out,"verify/desktop.json")
    if target.exists():
        require(receipt.exists() and sha(target)==read_json(receipt)["sha256"],
                "Modified application archive. Select a new LATTICEMC_OUT.")
    with tempfile.TemporaryDirectory(dir=out/"tmp",prefix="bundle-") as folder:
        stage = Path(folder)
        app = stage/"LatticeMC-Studio"
        scripts = profile(source,app/"Studio")
        runtime(app,files)
        notices.delivered(app)
        identity(app,stage,scripts)
        compile_cs(app,stage,app/"LatticeMC Studio.exe")
        check_app(app)
        manifest = tree(app)
        require(len(manifest)==WINDOWS["application_files"] and "LatticeMC Studio.exe" in manifest,
                "Unexpected package output. Review changes to the pinned installer inventory.")
        tmp = stage/target.name
        archive(app,manifest,tmp)
        info = {"version":WINDOWS["version"],"sha256":sha(tmp),"bytes":tmp.stat().st_size,
                "files":manifest,"source":sha(out/"verify/source.json")}
        target.parent.mkdir(parents=True,exist_ok=True)
        tmp.replace(target)
        record(receipt,info)
        write(child(out,"obj/windows/Identity.cs"),(stage/"Identity.cs").read_bytes())
        print(f"Desktop: {len(manifest)} verified files, {target.name}",flush=True)
    return target


def probe(app,out):
    receipts = read_json(out/"verify/desktop.json")["files"]
    for name in ["LatticeMC Studio.exe","Desktop.sha256", *COMPONENTS]:
        require(sha(child(app,name)) == receipts[name], "The probe needs the matching preview")
    check_app(app)
    exe = child(out,"obj/probe/UIProbe.exe")
    compile_cs(app,child(out,"obj/windows"),exe,probe=True)
    return exe
