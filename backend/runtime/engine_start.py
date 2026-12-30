"""Isolated offline activation for Ubuntu 24.04 / WSL2, using only the Python standard library."""
from __future__ import annotations
from pathlib import Path, PurePosixPath
import ctypes, fcntl, hashlib, json, os, platform, pwd, re, resource, shutil, stat, sys, tarfile, tempfile
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT))
from engine_identity import CATALOG_SHA

def need(condition,message):
    if not condition:raise ValueError(message)

def canonical(obj):return hashlib.sha256(json.dumps(obj,sort_keys=True,separators=(',',':')).encode()).hexdigest()

def file_sha(path):
    with path.open('rb') as fp:return hashlib.file_digest(fp,'sha256').hexdigest()

def status(line):
    print('PROGRESS 1',line,flush=True)

def check_os():
    need(platform.machine()=='x86_64' and sys.version_info>=(3,12),
         '计算组件需要 Ubuntu 24.04 x64 和 Python 3.12。')
    need('microsoft' in platform.release().lower() and 'wsl2' in platform.release().lower(),
         '请使用 WSL2，先用 wsl -l -v 核实发行版版本。')
    osid=platform.freedesktop_os_release()
    need(osid.get('ID')=='ubuntu' and osid.get('VERSION_ID')=='24.04',
         '已选 Linux 发行版与计算组件不匹配，请选择 Ubuntu 24.04。')
    for so,package in [('libxerces-c-3.2.so','libxerces-c3.2t64'),('libgomp.so.1','libgomp1')]:
        try:ctypes.CDLL(so)
        except OSError:raise ValueError('Ubuntu 缺少 '+package+' 或其依赖，请按说明安装后再检查。') from None
    need(Path('/usr/bin/ldd').is_file(),'请安装 Ubuntu 的 libc-bin。')

def private_cache():
    home=Path(pwd.getpwuid(os.getuid()).pw_dir)
    need(home.is_absolute() and home.is_dir() and home.stat().st_uid==os.getuid(),
         '请为当前 WSL 账户设置可用的个人目录。')
    cache=home/'.local/share/latticemc-studio/v1'
    need(cache.resolve()==cache and not re.search(r'[\n\r:;]',str(cache)),'请检查 WSL 账户的计算缓存路径。')
    cache.mkdir(parents=True,exist_ok=True,mode=0o700)
    need(cache.stat().st_uid==os.getuid() and not (cache.stat().st_mode&0o077),'请检查 WSL 计算缓存的用户权限。')
    return cache

def inventory(folder,full):
    stamps={}; rows={}; base=folder.parent
    def visit(p):
        with os.scandir(p) as files:
            for item in files:
                s=item.stat(follow_symlinks=False)
                if stat.S_ISDIR(s.st_mode):
                    visit(item.path)
                else:
                    need(stat.S_ISREG(s.st_mode) and s.st_nlink==1,'计算缓存出现链接或特殊文件。')
                    rel=os.path.relpath(item.path,base)
                    stamps[rel]=(s.st_size,s.st_ino,s.st_mode,s.st_mtime_ns,s.st_ctime_ns)
                    if full:rows[rel]=file_sha(Path(item.path))
    visit(folder)
    return canonical(stamps),canonical(rows) if full else None,len(stamps)

def unpack(src,base,row):
    count=size=0
    # Read the Windows drive once in large blocks, then expand exactly those verified bytes in WSL.
    with src.open('rb') as source,tempfile.TemporaryFile(dir=base) as raw:
        digest=hashlib.sha256()
        for buf in iter(lambda:source.read(2**21),b''):
            digest.update(buf); raw.write(buf)
        need(digest.hexdigest()==row['sha256'],'校验失败，请重新解压 '+src.name)
        raw.seek(0)
        with tarfile.open(fileobj=raw,mode='r|gz',bufsize=2**17) as archive:
            for item in archive:
                path=PurePosixPath(item.name)
                need(path.parts and path.parts[0]==row['root'] and not path.is_absolute() and '..' not in path.parts
                     and '\\' not in item.name and ':' not in item.name and (item.isfile() or item.isdir()),
                     '资源包包含异常路径或特殊文件。')
                if not item.isfile():continue
                count+=1;size+=item.size
                need(count<=row['count'] and size<=row['unpacked'],'解压的计算资源超出清单。')
                dst=base/path
                dst.parent.mkdir(parents=True,exist_ok=True)
                with archive.extractfile(item) as fd,dst.open('xb') as out:
                    shutil.copyfileobj(fd,out,1024**2)
                dst.chmod(0o500 if path.parts[0]=='engine' and ('bin' in path.parts or '.so' in path.name) else 0o400)
    need(count==row['count'] and size==row['unpacked'],'解压的计算资源不完整。')

def activate(cache,src,row,full):
    name=row['root']
    dest=cache/(name+'-'+row['sha256'][:20]); final=dest/name
    message='本机计算缓存校验失败，请按说明清理并重新展开 '+name+'。'
    if dest.exists():
        need(dest.resolve()==dest and final.resolve()==final and final.is_dir(),message)
        stamp=dest/'checked'
        need(stamp.is_file() and not stamp.is_symlink() and stamp.stat().st_size==64,message)
        meta,tree,count=inventory(final,full)
        need(count==row['count'] and (not full or tree==row['tree']),message)
        if meta!=stamp.read_text('ascii'):
            if not full:need(inventory(final,True)[1]==row['tree'],message)
            stamp.write_text(meta,encoding='ascii')
        return final
    need(src.is_file() and not src.is_symlink() and src.stat().st_size==row['bytes'],
         '缺少或未完整解压 '+src.name+'，请将计算程序和物理资源解压至同一目录。')
    need(shutil.disk_usage(cache).free>row['unpacked']+row['bytes']+256*2**20,'WSL 磁盘空间不足，无法展开 '+name+'。')
    status('首次检查，正在核对并展开 '+name+'。可同时浏览 CT 和准备布球。')
    with tempfile.TemporaryDirectory(dir=cache,prefix='.extract-') as temp:
        tmp=Path(temp); part=tmp/'payload';part.mkdir()
        unpack(src,part,row)
        meta,tree,count=inventory(part/name,True)
        need(tree==row['tree'] and count==row['count'],message)
        (part/'checked').write_text(meta,encoding='ascii')
        os.rename(part,dest)
    return final

def prepare(cache,full):
    cat=ROOT/'engine_manifest.json'
    need(not cat.is_symlink() and file_sha(cat)==CATALOG_SHA,'计算组件清单与程序版本不符。')
    manifest=json.loads(cat.read_bytes())
    need(manifest['format']=='latticemc-portable-1' and len(manifest['datasets'])==12,'物理资源清单有误。')
    for path,expected in manifest['source'].items():
        p=ROOT/path
        need(p.resolve()==p and p.is_file() and file_sha(p)==expected,'计算程序文件有变动，请重新解压 '+path+'。')
    fd=os.open(cache/'install.lock',os.O_NOFOLLOW|os.O_RDWR|os.O_CREAT,0o600)
    with os.fdopen(fd,'r+b') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        need(all(r['root'] and re.fullmatch('[a-zA-Z0-9_.-]+',r['root']) for r in manifest['datasets']),
             '物理资源目录有误。')
        engine=activate(cache,ROOT.parent/'Engine/engine.tar.gz',manifest['engine'],full)
        for r in manifest['datasets']:
            os.environ[r['env']]=str(activate(cache,ROOT.parent/'Physics'/r['file'],r,full))
    return engine,manifest

def main(args):
    os.umask(0o077)
    resource.setrlimit(resource.RLIMIT_CORE,(0,0))
    need(args and args[0]!='--build','此发行包不需要现场编译。')
    check_os()
    if args == ['--platform-check']:
        # Discovery only. Do not expand physics data or initialize CUDA in candidates.
        print('LATTICEMC_PLATFORM_READY', flush=True)
        return 0
    cache=private_cache()
    status('正在核对离线计算组件及物理资源。')
    engine,manifest=prepare(cache,args==['--doctor'])
    (cache/'scratch').mkdir(exist_ok=True)
    os.environ.update(HOME=str(cache),LATTICE_RUNTIME=str(engine),G4LAB=str(engine),
        CELERPREFIX=str(engine/'prefix'),Geant4_DIR=str(engine/'lib'),
        LD_LIBRARY_PATH=str(engine/'lib')+':/usr/lib/wsl/lib',
        CUDA_CACHE_PATH=str(cache/'cuda'),TMPDIR=str(cache/'scratch'),
        OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',PATH='/usr/bin:/bin:/usr/lib/wsl/lib')
    from runtime_backend import run
    return run(args,engine,cache,manifest)

if __name__=='__main__':
    try:sys.exit(main(sys.argv[1:]))
    except (ValueError,KeyError,tarfile.TarError,EOFError,OSError,ImportError) as e:
        msg=str(e) if isinstance(e,ValueError) and re.search('[\u4e00-\u9fff]',str(e)) else (
            'WSL 空间不足，请释放空间后重新检查。' if getattr(e,'errno',None)==28 else
            '无法加载离线组件。请确认程序及资源已完整解压，WSL 用户目录可读写。')
        print('ERROR',' '.join(msg.splitlines())[:450],flush=True)
        sys.exit(1)
