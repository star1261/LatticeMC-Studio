"""LatticeMC Studio local developer entry point."""
from __future__ import annotations

import argparse
import os
from pathlib import Path
import subprocess
import sys
import tomllib

sys.dont_write_bytecode = True
from tools import workspace as ws


def local_settings():
    """Only explicit environment variables override this machine's local paths."""
    filename = ws.child(ws.ROOT,".studio-local.toml")
    if filename.exists():
        mapping = {"out":"LATTICEMC_OUT","dependencies":"LATTICEMC_DEPS",
                   "runtime":"LATTICE_RUNTIME","wsl":"LATTICE_WSL","data":"LATTICE_DATA","browser":"LATTICE_TEST_BROWSER"}
        local = tomllib.loads(filename.read_text("utf8"))
        for name,folder in local.items():
            ws.require(name in mapping and isinstance(folder,str) and folder, "Invalid .studio-local.toml")
            if name == "wsl" or (name == "runtime" and folder.startswith("/")):
                os.environ.setdefault(mapping[name], folder)
            else:
                os.environ.setdefault(mapping[name],str((ws.ROOT/folder).resolve()))
    for key in ("PYTHONDONTWRITEBYTECODE","PYTHONUTF8","OPENBLAS_NUM_THREADS","OMP_NUM_THREADS"):
        os.environ[key]="1"


def options(args):
    parser = argparse.ArgumentParser(description="LatticeMC Studio 本地构建、启动与验证")
    commands = parser.add_subparsers(dest="command",required=True)
    commands.add_parser("prepare",help="核验清单，生成兼容旧导入路径的开发目录")
    run = commands.add_parser("run",help="运行原工作台本机服务")
    run.add_argument("--no-browser",action="store_true")
    setup = commands.add_parser("bootstrap", help="从公开源码构建并验证独立计算环境")
    setup.add_argument("--wsl", required=True, help="明确选择 WSL 2 的 Ubuntu 24.04 发行版")
    setup.add_argument("--prefix", default="/opt/latticemc-source/0.15", help="WSL 内的专用空目录，重跑时复用")
    setup.add_argument("--jobs", type=int, choices=range(1, 17), help="并行编译上限，默认按可用资源选择")
    setup.add_argument("--install-deps", action="store_true", help="在所选 Ubuntu 里安装工具链和 CUDA 12.9 开发库")
    setup.add_argument("--offline", action="store_true", help="仅使用已核验的下载缓存及已安装工具链")
    setup.add_argument("--archives", type=Path, help="可选，预先下载的公开源码及物理数据所在的 Windows 目录")
    commands.add_parser("smoke", help="在独立合成算例上验证 CPU 和 GPU 的实际剂量输出")
    commands.add_parser("native",help="向 run.sh 传参，如 native --doctor 或 native --build")
    tests = commands.add_parser("test",help="运行项目结构、Python 和前端测试")
    tests.add_argument("--history",type=Path,help="可选，只读校验外部汇总记录")
    tests.add_argument("--repository-only",action="store_true",help="只跑结构和打包单元测试")
    build = commands.add_parser("build",help="离线构建 Windows 桌面程序及安装包")
    build.add_argument("--rebuild",action="store_true",help="忽略可复用的构建结果")
    commands.add_parser("preview",help="从核验过的安装包展开独立预览目录")
    launch = commands.add_parser("desktop",help="打开独立桌面窗口，使用已验证的本机构建")
    launch.add_argument("--source-if-unbuilt", action="store_true",
                        help="双击启动且没有桌面构建时打开源码工作台")
    launch.add_argument("--viewer",action="store_true",help="只浏览、导入、准备计划")
    launch.add_argument("--data",type=Path,help="可选的独立数据目录")
    launch.add_argument("--gpu",type=int)
    launch.add_argument("--wsl")
    verify = commands.add_parser("verify",help="校验安装包和预览目录")
    verify.add_argument("--full",action="store_true",help="隔离试装、回滚、卸载和损坏包测试")
    verify.add_argument("--ui",action="store_true",help="无界面的 WebView2 合成病例测试")
    verify.add_argument("--startup",action="store_true",help="空白目录验证纯浏览、CPU 降级及自动设备检测")
    verify.add_argument("--fixture",type=Path,help="可选的合成剂量测试记录，启用完整交互回归")
    if args and args[0]=="native" and len(args)>1:
        return argparse.Namespace(command="native",argv=args[1:])
    return parser.parse_args(args)


def check_data(data, out):
    value = ws.canonical(data)
    ws.require(not any(value.is_relative_to(root) or root.is_relative_to(value)
                       for root in (out,ws.ROOT)), "资料目录必须独立于源码与构建目录")
    return value


def exercise(source,out,args):
    from tools import checks
    for suite in ("tests/repository","tests/installer","tools/native"):
        subprocess.run([sys.executable,"-B","-X","utf8","-m","unittest","discover",
                        "-s",str(ws.ROOT/suite),"-p","test_*.py"],cwd=ws.ROOT,check=True)
    if not args.repository_only:
        checks.python(source,out)
        if args.history:
            checks.historical(source,out,args.history)
        checks.javascript(source,out)


def launch_args(args,out):
    result = []
    if args.viewer:
        result.append("--viewer")
    if args.data is not None:
        result += ["--data",str(check_data(args.data,out))]
    if args.gpu is not None:
        result += ["--gpu",str(args.gpu)]
    if args.wsl:
        result += ["--wsl",args.wsl]
    return result


def source_launch(args, out):
    # Keep explicit desktop options and existing previews on their normal
    # verification path. A broken receipt must never trigger a fallback.
    if not args.source_if_unbuilt or args.viewer or any(
            value is not None for value in (args.data, args.wsl, args.gpu)):
        return False
    return not any(os.path.lexists(out / "verify" / name)
                   for name in ("preview.json", "release.json", "desktop.json"))


def main(argv):
    args = options(argv)
    local_settings()
    command = args.command
    out = ws.defaults()
    with ws.locked(out):
        if command == "desktop" and source_launch(args, out):
            print("未生成桌面版，打开源码工作台。", flush=True)
            command, args = "run", options(["run"])
        if command=="desktop":
            from tools import release
            app = release.last_preview(out)
            if app:
                print(f"Opening verified desktop: {app}",flush=True)
                return subprocess.Popen([app/"LatticeMC Studio.exe",*launch_args(args,out)],cwd=app).poll() or 0
        source = ws.stage(out)
        if command=="prepare":
            return 0
        if command in ("bootstrap", "smoke", "native", "run"):
            from tools import source_build
            if command == "bootstrap":
                source_build.bootstrap(args, source, out)
                return 0
            source_build.select(out)
            if command == "smoke":
                source_build.smoke(source, out)
                return 0
        if command=="run":
            data = check_data(os.getenv("LATTICE_DATA") or ws.ROOT.parent/"LatticeMC-DevData",out)
            os.environ["LATTICE_DATA"]=str(data)
            cmd=[sys.executable,"-s","-B","-X","utf8","server.py"]
            if args.no_browser:
                cmd.append("--no-browser")
            return subprocess.run(cmd,cwd=source).returncode
        if command=="native":
            from tools import native
            return native.run(source,getattr(args,"argv",["--doctor"]))
        if command=="test":
            exercise(source,out,args)
            return 0
        from tools import release,desktop,installer
        if command=="build":
            release.build(source,out,args.rebuild)
            return 0
        ws.require((out/"verify/release.json").is_file(),"请先使用 python -B studio.py build 生成桌面版。")
        if command=="verify":
            release.verified_setup(out)
            (installer.verify_full if args.full else installer.verify)(out)
        app = release.preview(out)
        if command=="desktop":
            return subprocess.Popen([app/"LatticeMC Studio.exe",*launch_args(args,out)],cwd=app).poll() or 0
        if command=="verify" and args.startup:
            from tools import startup_qa
            startup_qa.run(app,out)
        if command=="verify" and (args.ui or args.fixture):
            from tools import desktop_qa
            desktop_qa.run(app,desktop.probe(app,out),source,out,args.fixture)
    return 0


if __name__=="__main__":
    try:
        sys.exit(main(sys.argv[1:]))
    except (OSError,ValueError,ws.BuildError,subprocess.CalledProcessError,subprocess.TimeoutExpired) as exc:
        print("LatticeMC 构建或检查失败。"+str(exc),file=sys.stderr)
        sys.exit(1)
