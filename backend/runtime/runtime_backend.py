"""Dispatch the verified prebuilt engines. No CMake, user profile or system CUDA toolkit needed."""
from __future__ import annotations
import csv, fcntl, hashlib, json, os, re, stat, sys
from pathlib import Path
import settings as st
import transport as tr
from transport import need, Problem, progress, SRC

SMI='/usr/lib/wsl/lib/nvidia-smi'
def device_info(driver):
    index=driver.env.get('LATTICEMC_GPU_INDEX','0')
    need(re.fullmatch(r'0|[1-9][0-9]?',index),'显卡编号无效。')
    need(os.access(SMI,os.X_OK),'WSL 未检测到 NVIDIA 驱动。')
    try:
        line=driver.capture(SMI,'--id='+index,'--query-gpu=index,uuid,name,compute_cap,driver_version,memory.free,memory.total',
                            '--format=csv,noheader,nounits')
        need(len(line.splitlines())==1,'显卡选择不唯一。')
        number,uid,name,sm,version,free,total=next(csv.reader([line],skipinitialspace=True,strict=True))
        need(number==index and re.fullmatch(r'GPU-[0-9A-Fa-f]{8}(?:-[0-9A-Fa-f]{4}){3}-[0-9A-Fa-f]{12}',uid),
             '显卡标识核对失败。')
        need(len(name)<=84 and name.isprintable() and re.fullmatch(r'[0-9.]{3,20}',version),'显卡驱动信息不完整。')
        need(re.fullmatch(r'[1-9][0-9]?\.[0-9]',sm),'显卡架构信息不完整。')
        arch=sm.replace('.','')
        need(arch in driver.catalog['targets'],'本版未包含计算能力 '+sm+' 的完整内核。')
        need(0<=int(free)<=int(total) and int(total)>0,'无法取得所选设备的可用显存。')
        need(driver.env.get('LATTICEMC_GPU_UUID',uid)==uid,'所选显卡发生变化，请重新检查环境。')
        driver.env['CUDA_VISIBLE_DEVICES']=uid
        exe=driver.engine/'bin/device_check'
        driver.verify_path(exe)
        driver.verify_system(driver.capture('ldd',str(exe)),probe=True)
        try:
            status=driver.capture(str(exe)).split()
        except Problem as e:
            raise Problem('显卡双精度自检未通过，请检查驱动版本、WSL 支持和空闲显存。') from e
        need(len(status)==7 and status[0]==arch and status[1]=='12090' and status[-1].lower()==uid[4:].replace('-','').lower()
             and int(status[5])>0,'CUDA 实际设备、架构或运行库不匹配。')
        driver.uid=uid
        return dict(index=int(index),name=name,sm=sm,driver=version,total_mib=int(total),free_mib=int(free),sms=int(status[5]))
    except (ValueError,csv.Error,StopIteration) as err:
        raise Problem('无法读取所选显卡，请检查驱动和设备编号。') from err

class ReleaseDriver(tr.Backend):
    def __init__(self,root=None):
        super().__init__(root)
        self.sealed_engine=True
        self.uid=None
        self.build=self.engine/'bin/regular'
        self.exe=self.build/'lattice_gpu'
        self.orange=self.engine/'orange'
        self.libs={'cpu':self.engine/'combined','gpu':self.engine/'loss-spline'}
        self.nav=self.engine/'ct-nav-v2'
        self.arch='native'
        self.env['CUDA_VISIBLE_DEVICES']='-1'
        # Share only CUDA-generated kernels within a private per-user, per-engine cache.
        # Neither input data nor simulation results go here. CUDA checks its own driver cache keys.
        for folder in (self.cache/'cuda',self.cache/'cuda'/self.catalog['engine']['sha256']):
            folder.mkdir(exist_ok=True,mode=0o700)
            need(folder.resolve()==folder and folder.is_dir() and folder.stat().st_uid==os.getuid()
                 and not folder.stat().st_mode&0o077,'请检查 WSL 内核缓存权限。')
        self.env['CUDA_CACHE_PATH']=str(folder)
        self.env['CUDA_CACHE_DISABLE']='0'
        self.gpu_status=None

    def expected(self,path):
        need(path.is_relative_to(self.engine) and path.resolve()==path,'计算组件路径无效。')
        rel=path.relative_to(self.engine).as_posix()
        value=self.catalog['files'].get(rel)
        need(value,'计算组件未登记 '+path.name+'。')
        return value

    def recorded(self,path,expected):
        if path.is_relative_to(self.engine):need(expected==self.expected(path),'计算组件摘要不一致 '+path.name+'。')
        super().recorded(path,expected)

    def verify_path(self,p):
        self.recorded(p,self.expected(p))

    def verify_plan(self,plan,fp):
        # The original script and object digests are tied to a sealed, independently checked build receipt.
        for name in ('plan.json','lib/fingerprint.json','verified.json'):
            path=self.nav/name
            need(self.verified[path]==self.expected(path),'CT 组件与本版编译记录不匹配。')
        need(plan.get('format')=='studio-ct-source-1' and fp.get('label')=='studio-ct-source'
             and plan.get('arch')==self.catalog['arch'] and plan.get('source_hash')==tr.source_receipt.SOURCE and
             plan.get('source_changes')==self.catalog['patches'][self.nav.name] and
             plan.get('objects')==len(fp.get('object_hashes',{})) and 0<plan['header_cuda_users']<=plan['cuda_objects']<plan['objects'] and
             plan['header_cuda_users']<plan['header_users'] and tr.source_receipt.mapping(plan.get('scripts'),tr.source_receipt.SCRIPTS),
             'CT 二进制构建记录不完整。')

    def lock(self):
        path=self.cache/'compute.lock'
        fh=os.fdopen(os.open(path,os.O_CREAT|os.O_NOFOLLOW|os.O_RDWR,0o600),'r+b')
        try:fcntl.flock(fh,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError as e:
            fh.close()
            raise Problem('本机已有一项计算任务，请等它结束后重试。') from e
        return fh

    def check_tools(self,require_gpu):
        progress(4,'已定位 WSL2 预编译计算组件。')
        if not require_gpu and not self.diagnosing:return
        caps=dict(cpu=True,gpu=False)
        try:
            props=device_info(self)
            # A passed startup kernel is not a dose benchmark.
            label=props['name']+' · SM '+props['sm']+' · '+str(props['free_mib'])+' MiB 可用 · 驱动 '+props['driver']
            self.gpu_status=props
            caps.update(gpu=True,device_id=self.uid,device=props,summary='CPU 可用。'+label+'。已通过 GPU 启动自检。')
        except Problem as e:
            self.env['CUDA_VISIBLE_DEVICES']='-1'
            reason=str(e)[:105]
            if require_gpu:raise Problem(reason+' 当前任务未运行，也未切换到 CPU。') from e
            caps.update(gpu_reason=reason,summary='CPU 可用。GPU 未就绪。'+reason)
        if self.diagnosing:progress(5,'CAPS '+json.dumps(caps,ensure_ascii=False,separators=(',',':')))
        else:progress(5,caps['summary'])

    def free_vram(self):
        need(self.uid and self.env.get('CUDA_VISIBLE_DEVICES')==self.uid,'尚未锁定计算显卡。')
        text=self.capture(SMI,'--id='+self.uid,'--query-gpu=uuid,memory.free','--format=csv,noheader,nounits')
        fields=[v.strip() for v in text.split(',')]
        need(len(fields)==2 and fields[0]==self.uid and fields[1].isdigit(),'所选显卡的可用显存无法核对。')
        return int(fields[1])*2**20

    def check_physics(self):
        for item in self.catalog['datasets']:
            need(Path(self.env.get(item['env'],'')).name==item['root'],'物理资源映射错误 '+item['name']+'。')
        em=Path(self.env['G4LEDATA'])
        need(all((em/p).is_dir() for p in ('brem_SB','epics2017/phot','comp')),'电磁物理数据不完整。')
        self.verify_path(self.engine/'bin/device_check')
        for file in ('Config.hh','Version.hh'):
            self.verify_path(self.cel/'include/corecel'/file)
        text='\n'.join((self.cel/'include/corecel'/file).read_text('utf8') for file in ('Config.hh','Version.hh'))
        for key,expected in tr.DEFINES.items():
            values=re.findall(r'^[ \t]*#[ \t]*define[ \t]+CELERITAS_'+key+r'\b([^\r\n]*)',text,re.M)
            need([v.strip() for v in values]==[expected],'物理配置不匹配 '+key+'。')
        for p in sorted((self.engine/'lib').iterdir()):self.verify_path(p)
        progress(8,'已核对 Geant4 11.4.3、Celeritas 0.7.1、双精度配置及 12 组物理资源。')

    def verify_system(self,text,probe=False,library=False):
        need('not found' not in text,'计算端缺少运行库，请核对 Ubuntu 的 libxerces-c3.2t64 和 libgomp1。')
        seen=set()
        for name,raw in re.findall(r'^\s*(\S+)\s+=>\s+(/.+?)\s+\(0x[\da-fA-F]+\)',text,re.M):
            if name in tr.LIBS:continue
            path=Path(raw).resolve()
            if name.startswith(('libG4','libcudart')):
                need(path==self.engine/'lib'/name and self.expected(path),'实际运行库位置不匹配 '+name+'。')
                seen.add(name)
            else:
                need(path.is_relative_to('/usr/lib') or path.is_relative_to('/lib'),
                     '系统动态库位置不匹配 '+name+'。')
        need((library or 'libcudart.so.12' in seen) and (probe or 'libG4global.so' in seen),'计算端未加载指定的 CUDA 或 Geant4 运行库。')

    def capture(self,*args,env=None):
        val=super().capture(*args,env=env)
        if args[0]=='ldd':self.verify_system(val,probe=Path(args[1]).name=='device_check',library=Path(args[1]).name=='libaccel.so')
        return val

    def check_libraries(self,include_nav=False):
        super().check_libraries(include_nav)
        for p in (self.orange/'rect.json',self.libs['cpu']/'fingerprint.json',self.libs['gpu']/'fingerprint.json',
                  self.libs['gpu']/'changes.json'):
            need(self.verified[p]==self.expected(p),'物理库记录不匹配 '+p.name+'。')

    def doctor(self,require_gpu=True,include_nav=False):
        progress(2,'正在检查 CPU 和 GPU 计算组件。')
        self.check_tools(require_gpu and not self.diagnosing)
        self.check_physics()
        self.check_libraries(include_nav)
        for key in st.SPECTRA:st.spectrum_bytes(key)
        for arm in self.libs:self.links(self.libs[arm]/'libaccel.so',arm)
        if include_nav:self.links(self.nav/'lib/libaccel.so','gpu',exact=True)
        if self.diagnosing:
            v2=self.nav
            try:
                for media in (False,True):
                    if media:
                        self.nav=v2.with_name('ct-nav-v3')
                        self.density_nav=True
                        gpu=tr.checked_json(self.libs['gpu']/'fingerprint.json','物理库记录')
                        self.check_navigation(gpu['libraries'])
                    for extra in ('','-influence'):
                        exe=self.engine/'bin'/('regular'+('-media' if media else '')+extra)/'lattice_gpu'
                        self.verify_path(exe)
                        need(os.access(exe,os.X_OK),'计算程序没有执行权限。')
                        self.links(exe,'gpu',exact=True)
                        if not extra:self.links(exe,'cpu')
            finally:
                self.nav=v2;self.density_nav=False
        progress(12,'已核对运行库、材料、能谱和几何导航记录。')

    def compile(self):
        self.check_cancel()
        self.verify_path(self.exe)
        need(os.access(self.exe,os.X_OK),'预编译程序无执行权限。')
        for arm in self.libs:self.links(self.exe,arm)
        self.links(self.exe,'gpu',exact=True)
        if self.root:
            st.write(self.root/'engine.json',dict(release=self.catalog['engine']['sha256'],gpu=self.gpu_status,
                 binary=self.build.name,precision='double',targets=self.catalog['targets']))
        progress(20,'预编译计算程序和本次运行库核对通过。')

    def execute(self,mode):
        if mode=='--doctor':
            self.doctor(require_gpu=False,include_nav=True)
            progress(76,'计算环境检查完成。')
            return
        return super().execute(mode)

def run(args,engine,cache,manifest):
    ReleaseDriver.cache=cache
    ReleaseDriver.engine=engine
    ReleaseDriver.catalog=manifest
    ReleaseDriver.diagnosing=args==['--doctor']
    tr.Backend=ReleaseDriver
    return tr.main(args)
