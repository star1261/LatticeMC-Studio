"""Desktop side of the packaged engine. No changes to system WSL settings."""
from __future__ import annotations
import os, re, subprocess, functools, json
from pathlib import Path
from settings import check

HOME=Path(__file__).resolve().parent
DISTRIBUTIONS=('Ubuntu-24.04','Ubuntu','G4-Ubuntu')
MESSAGE='计算需要 WSL2 和 Ubuntu 24.04。可继续浏览、导入和布球，安装指引见「使用说明」。'
def _index():
    s=os.environ.get('LATTICEMC_GPU_INDEX','0')
    check(re.fullmatch(r'0|[1-9][0-9]?',s),'显卡序号应为 0 至 99。')
    return s

@functools.lru_cache(maxsize=1)
def distribution():
    check(os.environ.get('LATTICEMC_VIEWER')!='1','当前为浏览模式。需要计算时，请用默认方式重新启动。')
    exe=Path(os.environ.get('SystemRoot',''))/'System32/wsl.exe'
    check(exe.is_absolute() and exe.is_file(),MESSAGE)
    try:
        out=subprocess.run([str(exe),'--list','--quiet'],stdin=subprocess.DEVNULL,stdout=subprocess.PIPE,
                           stderr=subprocess.DEVNULL,cwd=exe.parent,timeout=12,
                           creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0),env=dict(os.environ,WSL_UTF8='1'))
        check(out.returncode==0,MESSAGE)
        lines=out.stdout.decode('utf-16-le' if b'\0' in out.stdout else 'utf-8-sig',errors='replace')
    except (OSError,subprocess.SubprocessError):
        raise ValueError(MESSAGE) from None
    available={v.strip().strip('\ufeff').casefold():v.strip().strip('\ufeff') for v in lines.splitlines()}
    preferred=os.environ.get('LATTICEMC_WSL','')
    if preferred:check(re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9._-]{0,62}',preferred),'请检查指定的 WSL 发行版名。')
    if preferred:
        check(preferred.casefold() in available,'没有找到指定的 WSL 发行版。请用 wsl -l -v 核对名称。')
        return str(exe),available[preferred.casefold()]
    candidates=[available[n.casefold()] for n in DISTRIBUTIONS if n.casefold() in available]
    check(candidates, MESSAGE)
    # With one candidate the regular diagnostic provides the exact package error.
    if len(candidates)==1:return str(exe),candidates[0]
    for name in candidates:
        if _compatible(exe,name):return str(exe),name
    raise ValueError('没有找到可用的 Ubuntu 24.04 计算环境。请在安装助手中检查 WSL 版本与运行库。')

def _compatible(exe,distro):
    """Use the packaged driver's actual requirements before choosing among several names."""
    root=HOME.resolve()
    directory='/mnt/'+root.drive[0].lower()+'/'+root.relative_to(root.anchor).as_posix()
    try:
        test=subprocess.run([str(exe),'--distribution',distro,'--cd',directory,'--exec',
            '/usr/bin/env','-i','PATH=/usr/bin:/bin:/usr/lib/wsl/lib','LC_ALL=C.UTF-8',
            '/usr/bin/python3','-I','-B','-S','-X','utf8','./engine_start.py','--platform-check'],
            stdin=subprocess.DEVNULL,stdout=subprocess.PIPE,stderr=subprocess.DEVNULL,
            cwd=exe.parent,timeout=18,env=dict(os.environ,WSL_UTF8='1'),
            creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
        return test.returncode==0 and test.stdout.strip()==b'LATTICEMC_PLATFORM_READY'
    except (OSError,subprocess.SubprocessError):
        return False

def command(path,path_fn):
    if path is None:
        distribution.cache_clear()
    exe,distro=distribution()
    index=_index()
    base=HOME.parent
    check((base/'Engine/engine.tar.gz').is_file(),'缺少 WSL 计算组件。请重新解压完整程序包。')
    # Avoid shell interpolation, the distro user's shell config and the Windows development environment.
    args=[exe,'--distribution',distro,'--cd',path_fn(HOME),'--exec','/usr/bin/env','-i',
          'PATH=/usr/bin:/bin:/usr/lib/wsl/lib','LC_ALL=C.UTF-8','LATTICEMC_GPU_INDEX='+index,
          '/usr/bin/python3','-I','-B','-S','-X','utf8','-u','./engine_start.py']
    pin=os.environ.get("LATTICEMC_GPU_UUID")
    if path is not None and pin:args.insert(args.index('/usr/bin/python3'),'LATTICEMC_GPU_UUID='+pin)
    return args+(['--doctor'] if path is None else ['--job',path_fn(path)])

def availability(details):
    # Report codes only come from the sealed driver. Always fail closed for malformed output.
    check(len(details)==1 and details[0].startswith('CAPS '),'计算组件未返回有效的设备状态。请重新执行检查。')
    try: caps=json.loads(details[0][5:])
    except (ValueError,TypeError):raise ValueError('设备状态格式异常。') from None
    check(isinstance(caps,dict) and caps.get('cpu') is True and type(caps.get('gpu')) is bool,
          '计算组件状态不完整。')
    check(isinstance(caps.get('summary'),str) and len(caps['summary'])<320,'计算组件缺少状态说明。')
    os.environ.pop('LATTICEMC_GPU_UUID',None)
    if caps['gpu']:
        uid=caps.pop('device_id','')
        check(isinstance(uid,str) and re.fullmatch(r'GPU-[0-9A-Fa-f]{8}(?:-[0-9A-Fa-f]{4}){3}-[0-9A-Fa-f]{12}',uid),'无法核对计算显卡。')
        device=caps.get('device')
        check(isinstance(device,dict) and type(device.get('index')) is int and
              str(device['index'])==_index() and type(device.get('sms')) is int and
              0<device['sms']<=4096 and isinstance(device.get('name'),str) and
              device['name'].strip() and device['name'].isprintable() and len(device['name'])<=84,
              '显卡编号、名称或多处理器数量未通过自检，无法安全恢复任务。')
        os.environ['LATTICEMC_GPU_UUID']=uid
    return caps

def can_use(env,engine):
    if env.get('state')!='ready':return False
    if engine not in ('cpu','gpu','pair','both'):return False
    return ((engine=='gpu' or env.get('cpu',True)) and (engine=='cpu' or env.get('gpu',True)))

def require(env,engine):
    check(env.get('state')=='ready',env.get('message') or '请先检查计算环境。')
    if engine!='cpu' and not env.get('gpu',True):
        raise ValueError(env.get('gpu_reason') or 'GPU 不可用。请检查显卡和驱动，或另选 CPU。')
    check(can_use(env,engine),'所选计算端未就绪。请先检查计算环境。')
