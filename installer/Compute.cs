using System;
using System.Collections.Generic;
using System.Diagnostics;
using System.IO;
using System.Linq;
using System.Text;
using System.Text.RegularExpressions;
using System.Threading.Tasks;
using System.Security.Cryptography;
using System.Security.Principal;

internal enum Situation {Ready, NeedWsl, NeedUbuntu, NeedPackages, Initialize, Incompatible, Failed, MissingTool}
internal sealed class Finding {
    internal readonly Situation State;
    internal readonly string Distribution,Headline,Detail,Button,Missing;
    internal Finding(Situation s,string distro,string h,string d,string b,string missing=""){
        State=s;Distribution=distro;Headline=h;Detail=d;Button=b;Missing=missing;
    }
}
internal sealed class CommandResult {
    internal int Code;internal string Text;
    internal CommandResult(int code,string text){Code=code;Text=text;}
}
internal sealed class Compute {
    internal const string Ubuntu="Ubuntu-24.04";
    internal const string Deps="python3 libc-bin libgomp1 libxerces-c3.2t64";
    internal static readonly string[] Candidates={Ubuntu,"Ubuntu","G4-Ubuntu"};
    internal static readonly string Wsl=Path.Combine(Environment.SystemDirectory,"wsl.exe");
    internal readonly Func<string,int,CommandResult> Read;
    readonly bool available;
    internal Compute():this(Run,File.Exists(Wsl)){}
    internal Compute(Func<string,int,CommandResult> run,bool tool){Read=run;available=tool;}
    internal static bool Allowed(string name){return Candidates.Contains(name,Files.CI);}
    internal static string Decode(byte[] b){
        if(b.Length==0)return "";
        return (b.Take(80).Contains((byte)0)?Encoding.Unicode:Encoding.UTF8).GetString(b).TrimStart('\ufeff').Replace("\0","");
    }
    internal static CommandResult Run(string args,int timeout){
        var pi=new ProcessStartInfo(Wsl,args){WorkingDirectory=Environment.SystemDirectory,UseShellExecute=false,
            RedirectStandardInput=true,RedirectStandardOutput=true,RedirectStandardError=true,CreateNoWindow=true};
        pi.EnvironmentVariables["WSL_UTF8"]="1";
        using(var output=new MemoryStream())using(var p=Process.Start(pi)){
            p.StandardInput.Close();
            Task stdout=p.StandardOutput.BaseStream.CopyToAsync(output);
            Task stderr=p.StandardError.BaseStream.CopyToAsync(Stream.Null);
            if(!p.WaitForExit(timeout)){
                // Only read-only probes have a time limit. Never interrupt apt or shut down a distribution.
                try{p.Kill();}catch{}
                return new CommandResult(-2,"");
            }
            if(!Task.WaitAll(new[]{stdout,stderr},5000))return new CommandResult(-2,"");
            return new CommandResult(p.ExitCode,Decode(output.ToArray()));
        }
    }
    internal static string Prefix(string distro,bool admin){
        Files.Need(Allowed(distro),"未识别的 Ubuntu 环境。");
        return "--distribution "+distro+(admin?" --user root":"")+" --cd / --exec ";
    }
    static Finding Bad(string detail){
        return new Finding(Situation.Failed,"","未能确认计算环境",detail,"重新检查");
    }
    static Finding Init(string d){
        return new Finding(Situation.Initialize,d,"需要先打开 "+d,"如首次启动，请按 Ubuntu 提示创建账户。完成后回到这里点「重新检查」。","打开 Ubuntu");
    }
    internal Finding Inspect(string preferred="auto"){
        bool automatic=preferred=="auto";
        Files.Need(automatic || Allowed(preferred),"请先选择支持的 Ubuntu 环境。");
        if(!available)return new Finding(Situation.MissingTool,"","未找到 Windows 的 WSL 工具","可以先浏览 CT 和准备布球。请参考安装说明，启用 WSL 2 后再配置。","查看说明");
        var list=Read("--list --quiet",15000);
        if(list.Code==-2)return Bad("WSL 响应超时。请先完成 Windows 更新或 Ubuntu 的首次启动。");
        var names=list.Code==0?list.Text.Split('\n').Select(x=>x.Trim().TrimStart('\ufeff')).Where(x=>x.Length>0).ToArray():new string[0];
        if(names.Length==0 && list.Code!=0 && Read("--status",12000).Code!=0 && Read("--version",10000).Code!=0)
            return new Finding(Situation.NeedWsl,"","需要启用 WSL 2","Windows 将请求管理员确认。启用后可能需要重启，再从开始菜单打开「配置计算环境」。","启用 WSL 2");
        string[] known=Candidates.Where(d=>names.Contains(d,Files.CI) && (automatic||Files.CI.Equals(d,preferred))).ToArray();
        if(!automatic && known.Length==0)return Bad("未找到 "+preferred+"。请核对发行版名称，或点「切换环境」选择自动检测。");
        if(known.Length==0){
            if(list.Code!=0 && list.Code!=1 && list.Code!=-1)return Bad("请检查 WSL 是否可用。可先打开工作台浏览影像。");
            return NeedUbuntu();
        }
        var detail=Read("--list --verbose",14000);
        if(detail.Code!=0)return Bad("无法获取 Linux 版本，请在 Windows 中检查 WSL 状态。");
        Finding pending=null;
        foreach(var d in known){
            var ver=Regex.Match(detail.Text,@"(?im)^[ \t*]*"+Regex.Escape(d)+@"[ \t]+[^\r\n]+?[ \t]+([12])[ \t]*\r?$");
            if(!ver.Success){if(pending==null)pending=Bad("无法识别 "+d+" 的 WSL 版本。请检查 Windows 子系统状态。");continue;}
            if(ver.Groups[1].Value!="2")continue;
            var prefix=Prefix(d,false);
            var os=Read(prefix+"/usr/bin/cat /etc/os-release",35000);
            if(os.Code!=0){if(pending==null)pending=Init(d);continue;}
            var facts=os.Text.Split('\n').Select(x=>x.Trim().Replace("\"","")).ToArray();
            if(!facts.Contains("ID=ubuntu")||!facts.Contains("VERSION_ID=24.04"))continue;
            var arch=Read(prefix+"/usr/bin/uname -m",12000);
            if(arch.Code!=0||arch.Text.Trim()!="x86_64")continue;
            var packages=Read(prefix+@"/usr/bin/dpkg-query -W --showformat=${Package}=${db:Status-Status}\n "+Deps,15000);
            var statuses=packages.Text.Split('\n').Select(x=>x.Trim()).ToArray();
            var missing=Deps.Split(' ').Where(x=>!statuses.Contains(x+"=installed")).ToArray();
            if(packages.Code<0 || packages.Code>1 || (packages.Code==0 && statuses.Length<4)){
                if(pending==null)pending=Bad("无法核对 "+d+" 的软件包记录，请检查 Ubuntu。");
                continue;
            }
            if(missing.Length>0){
                if(pending==null || pending.State!=Situation.NeedPackages)
                    pending=new Finding(Situation.NeedPackages,d,"需要补充 Ubuntu 运行库",d+" 缺少 "+String.Join("、",missing)+"。确认后从该系统的软件源安装。","安装运行库",String.Join(" ",missing));
                continue;
            }
            var ok=Read(prefix+"/usr/bin/python3 -I -B -S -c \"import ctypes,sys,platform; assert sys.version_info>=(3,12) and 'wsl2' in platform.release().lower(); ctypes.CDLL('libgomp.so.1'); ctypes.CDLL('libxerces-c-3.2.so'); print('READY')\"",14000);
            if(ok.Code!=0 || !ok.Text.Split('\n').Any(line=>line.Trim()=="READY")){
                if(pending==null)pending=Bad(d+" 中的 Python 或运行库自检未通过。请参阅安装说明。");
                continue;
            }
            return new Finding(Situation.Ready,d,"计算依赖检查通过",d+"   ·   Ubuntu 24.04 x64   ·   WSL 2\n工作台启动后会再检查计算引擎和显卡。","打开工作台");
        }
        if(pending!=null)return pending;
        if(automatic&&!known.Contains(Ubuntu))return NeedUbuntu();
        return new Finding(Situation.Incompatible,Ubuntu,"现有 Ubuntu 与本版不兼容","需要 WSL 2 和 Ubuntu 24.04 x64。现有系统会保留，请按说明核对版本。","查看说明");
    }
    static Finding NeedUbuntu(){
        return new Finding(Situation.NeedUbuntu,Ubuntu,"需要安装 Ubuntu 24.04","下载后请在 Ubuntu 窗口完成首次账户设置。其他 Linux 发行版会保留。","安装 Ubuntu");
    }
    internal string Location(){
        try{
            var drive=new DriveInfo(@"D:\");
            if(!drive.IsReady || drive.DriveType!=DriveType.Fixed || drive.DriveFormat!="NTFS")return "";
            string code;
            using(var h=new SHA256Cng())code=Files.Hex(h.ComputeHash(Encoding.UTF8.GetBytes(WindowsIdentity.GetCurrent().User.Value))).Substring(0,16);
            var path=@"D:\LatticeMC-WSL\Ubuntu-24.04-"+code;
            Files.NoLinks(path);
            if(Files.Exists(path))return "";
            var help=Read("--help",12000);
            if(help.Code==0 && help.Text.Contains("--location") &&
               drive.AvailableFreeSpace>=10L*1024*1024*1024 && Installation.CanCreate(path))return path;
        }catch{}
        return "";
    }
    internal static void Visible(string args,bool elevate){
        var pi=new ProcessStartInfo(Wsl,args){WorkingDirectory=Environment.SystemDirectory,UseShellExecute=true,WindowStyle=ProcessWindowStyle.Normal};
        if(elevate)pi.Verb="runas";
        using(Process p=Process.Start(pi))Files.Need(p!=null,"Windows 未启动 WSL，请检查系统设置。");
    }
    internal static void Interactive(Finding choice,string location){
        switch(choice.State){
            case Situation.NeedWsl: Visible("--install --no-distribution",true);return;
            case Situation.Initialize:
                Files.Need(Allowed(choice.Distribution),"环境名称有误。");Visible("--distribution "+choice.Distribution+" --cd /",false);return;
            case Situation.NeedUbuntu:
                if(location!=""){
                    Files.Need(Regex.IsMatch(location,@"^D:\\LatticeMC-WSL\\Ubuntu-24\.04-[0-9a-f]{16}$"),"请重新检查 Linux 安装位置。");
                    Files.NoLinks(location);Files.Need(!Files.Exists(location),"Ubuntu 安装位置已使用。");
                    Files.Need(new DriveInfo(@"D:\").AvailableFreeSpace>=10L*1024*1024*1024,"请先为 Ubuntu 和计算资源留出 10 GiB 磁盘空间。");
                    Directory.CreateDirectory(Path.GetDirectoryName(location));Files.NoLinks(location);
                }
                Visible("--install -d "+Ubuntu+(location==""?"":" --location \""+location+"\""),false);return;
            default:throw new InvalidOperationException("请重新检查计算环境。");
        }
    }
    internal Finding Packages(Finding choice,Action<string> status,string preferred="auto"){
        Files.Need(choice.State==Situation.NeedPackages && Allowed(choice.Distribution),"请先检查缺失的运行库。");
        var fresh=Inspect(preferred);
        if(fresh.State!=Situation.NeedPackages||fresh.Distribution!=choice.Distribution||fresh.Missing!=choice.Missing)return fresh;
        Files.Need(fresh.Missing.Length>0 && fresh.Missing.Split(' ').All(x=>Deps.Split(' ').Contains(x)),"需要重新核对运行库。");
        string pi=Prefix(choice.Distribution,true)+"/usr/bin/env -i PATH=/usr/sbin:/usr/bin:/sbin:/bin HOME=/root LC_ALL=C DEBIAN_FRONTEND=noninteractive /usr/bin/apt-get -o Acquire::Retries=2 -o Acquire::http::Timeout=30 -o Acquire::https::Timeout=30 -o DPkg::Lock::Timeout=60 ";
        status("正在刷新 Ubuntu 软件包索引");
        var update=Read(pi+"-o APT::Update::Error-Mode=any update",-1);
        if(update.Code!=0)return Bad("软件源刷新失败。请检查 Ubuntu 的网络、软件源和包管理器锁，然后重试。");
        status("正在安装 Ubuntu 运行库");
        var install=Read(pi+"--no-install-recommends --no-remove --no-upgrade -y install "+fresh.Missing,-1);
        if(install.Code!=0)return Bad("运行库安装未完成。请检查 Ubuntu 的磁盘空间和包管理状态，然后再试。");
        status("正在复核运行库");
        return Inspect(preferred);
    }
}
