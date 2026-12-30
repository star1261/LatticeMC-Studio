using System;
using System.Security.Cryptography;
using System.Security.Principal;
using System.Diagnostics;
using System.IO;
using System.Linq;
using Microsoft.Win32;
using System.Runtime.InteropServices;
using System.Collections.Generic;
using System.Windows.Forms;
using System.Text.RegularExpressions;

internal sealed class Installation {
    internal const string Product="LatticeMC Studio 0.15 RC3";
    internal const string Build="0.15.0-rc3";
    internal const string PathLeaf="Studio-0.15.0-rc3";
    const string AppKey=@"Software\Microsoft\Windows\CurrentVersion\Uninstall\LatticeMC.Studio.0150rc3";
    const string Owner="LatticeMC-Studio.0150.rc3.user";
    internal readonly string Key,Desktop,Start;
    internal Installation():this(AppKey,Environment.GetFolderPath(Environment.SpecialFolder.DesktopDirectory),
                Environment.GetFolderPath(Environment.SpecialFolder.Programs)){}
    internal Installation(string key,string desktop,string group){
        Key=key;Desktop=desktop;Start=Path.Combine(group,Product);
    }
    // Probe the nearest existing parent with a new private, empty directory.
    // Drive type and free space alone do not imply write access for this user.
    internal static bool CanCreate(string path){
        try{
            Files.NoLinks(path);
            if(Files.Exists(path))return false;
            var parent=new DirectoryInfo(Path.GetDirectoryName(path));
            while(parent!=null&&!parent.Exists)parent=parent.Parent;
            if(parent==null)return false;
            string probe=Files.Child(parent.FullName,".lmc-probe-"+Guid.NewGuid().ToString("N"));
            Files.MakePrivate(probe);
            Directory.Delete(probe,false);
            return true;
        }catch{return false;}
    }
    internal static string ChooseDirectory(string preferred,string fallback,Func<string,bool> usable){
        return usable(preferred)?preferred:fallback;
    }
    internal static string DefaultDirectory(){
        var preferred=Path.Combine(@"D:\","LatticeMC",PathLeaf);
        var fallback=Path.Combine(Environment.GetFolderPath(Environment.SpecialFolder.LocalApplicationData),"Programs","LatticeMC",PathLeaf);
        return ChooseDirectory(preferred,fallback,p=>{
            try{Files.Target(p,true);return CanCreate(p);}catch{return false;}
        });
    }
    internal static bool Elevated(){
        return new WindowsPrincipal(WindowsIdentity.GetCurrent()).IsInRole(WindowsBuiltInRole.Administrator);
    }
    internal static void WindowsCheck(){
        Files.Need(Environment.Is64BitOperatingSystem && Environment.Is64BitProcess,"本版需要 64 位 Windows。");
        using(var key=Registry.LocalMachine.OpenSubKey(@"SOFTWARE\Microsoft\NET Framework Setup\NDP\v4\Full"))
            Files.Need(key!=null && Convert.ToInt32(key.GetValue("Release",0))>=528040,"请先安装 .NET Framework 4.8。");
    }
    internal string Location(){
        using(var k=Registry.CurrentUser.OpenSubKey(Key)){
            if(k==null)return "";
            Files.Need((string)k.GetValue("StudioSetup") == Owner,"同名安装记录已存在，未做修改。");
            string root=Files.Target((string)k.GetValue("InstallLocation",""),false);
            return root;
        }
    }
    static void VerifyRecord(RegistryKey key,string root){
        Files.Need(key!=null && (string)key.GetValue("StudioSetup")==Owner &&
            (string)key.GetValue("DisplayName")==Product && (string)key.GetValue("DisplayVersion")==Build &&
            Files.CI.Equals((string)key.GetValue("InstallLocation"),root) &&
            Files.CI.Equals((string)key.GetValue("UninstallString"),"\""+Files.Child(root,Files.Helper)+"\" --uninstall"),
            "安装记录与本版不匹配，已保留原有文件和入口。");
    }
    internal bool NeedsRepair(string root){
        root=Files.Target(root,false);
        using(var key=Registry.CurrentUser.OpenSubKey(Key))VerifyRecord(key,root);
        // Never mistake inaccessible paths, redirected folders or a modified
        // (but present) helper for a missing installation.
        Files.Need(!Files.Exists(root)||Directory.Exists(root),"安装路径已被其他文件占用。");
        return !Files.Exists(Files.Child(root,Files.Helper));
    }
    internal static bool Separate(string a,string b){
        return !(a+"\\").StartsWith(b+"\\",StringComparison.OrdinalIgnoreCase) &&
               !(b+"\\").StartsWith(a+"\\",StringComparison.OrdinalIgnoreCase);
    }
    internal static string RepairDirectory(string desired,string prior){
        for(int i=1;i<=100;i++){
            string candidate=i==1?desired:desired+"-"+i;
            if(Separate(candidate,prior)&&!Files.Exists(candidate))return candidate;
        }
        throw new InvalidOperationException("请先核对原安装位置和可用的安装目录。");
    }
    internal void CheckRepair(string prior,string destination){
        Files.Need(Separate(prior,destination),"请选择与原安装目录分离的新位置。");
        Files.Need(NeedsRepair(prior),"原安装助手已恢复，请重新打开安装程序。");
        EnsureClosed(prior);
    }
    internal string Selection(string root){
        if(!Files.CI.Equals(Location(),root))return "";
        using(var k=Registry.CurrentUser.OpenSubKey(Key)){
            string selected=k.GetValue("Compute","auto") as string;
            return selected=="auto"||Compute.Allowed(selected)?selected:"";
        }
    }
    internal void SetChoice(string root,string distro){
        Files.Need(Files.CI.Equals(Location(),root) && (distro==""||distro=="auto"||Compute.Allowed(distro)),"没有匹配的安装记录。");
        using(var k=Registry.CurrentUser.OpenSubKey(Key,true)){
            VerifyRecord(k,root);
            k.SetValue("Compute",distro);
        }
    }
    internal string LinkOnDesktop {get{return Path.Combine(Desktop,Product+".lnk");}}
    internal string MenuApp {get{return Path.Combine(Start,Product+".lnk");}}
    internal string MenuConfig {get{return Path.Combine(Start,"配置计算环境.lnk");}}
    internal static string Opt(string name){return name=="auto"?"":Compute.Allowed(name)?"--wsl "+name:"--viewer";}
    // Native Windows shortcuts. Existing unrelated links must never be overwritten or removed.
    internal static bool Link(string path,string root,string args,bool remove,string replaced=null){
        if(string.IsNullOrEmpty(Path.GetDirectoryName(path)))return false;
        if(!File.Exists(path)&&remove)return true;
        Files.NoLinks(path);
        string manager=Files.Child(root,Files.Helper);
        if(!remove)Directory.CreateDirectory(Path.GetDirectoryName(path));
        dynamic shell=null,link=null;
        try{
            shell=Activator.CreateInstance(Type.GetTypeFromProgID("WScript.Shell",true));
            link=shell.CreateShortcut(path);
            if(File.Exists(path)){
                string target=(string)link.TargetPath;
                if((string)link.Arguments!=args)return false;
                if(Files.CI.Equals(target,manager)){
                    if(remove)File.Delete(path);
                    return true;
                }
                // Only retarget our exact former shortcut after a successful repair.
                if(remove||replaced==null||!Files.CI.Equals(target,Files.Child(replaced,Files.Helper)))return false;
            }
            if(remove)return true;
            link.TargetPath=manager;
            link.WorkingDirectory=root;
            link.Description=args=="--open"?Product+" · 仅供科研":"检查 WSL 2 和 Ubuntu 运行库";
            link.IconLocation=Files.Child(root,Files.Launcher)+",0";
            link.Arguments=args;
            link.Save();
            return File.Exists(path);
        }finally{
            if(link!=null)Marshal.FinalReleaseComObject(link);
            if(shell!=null)Marshal.FinalReleaseComObject(shell);
        }
    }
    internal string Register(string path,bool desktop,bool viewer,string replaced=null){
        string root=Files.Target(path,false),prior=Location();
        if(replaced==null)
            Files.Need(prior==""||Files.CI.Equals(prior,root),"此用户已经安装了同版本。请先通过安装助手管理现有版本。");
        else Files.Need(Files.CI.Equals(prior,replaced),"原安装记录已改变，请重新核对。");
        string helper=Files.Child(root,Files.Helper);
        Files.NoLinks(helper);
        Files.Need(File.Exists(helper) && new FileInfo(helper).Length==Identity.Stub,"安装助手不完整。");
        Files.CheckExecutable(root);
        if(replaced!=null)CheckRepair(replaced,root);
        using(var k=prior==""?Registry.CurrentUser.CreateSubKey(Key):Registry.CurrentUser.OpenSubKey(Key,true)){
            if(prior!="")VerifyRecord(k,prior);
            else Files.Need(k.GetValueNames().Length==0&&k.SubKeyCount==0,"同名安装记录已存在，未做修改。");
            k.SetValue("StudioSetup",Owner);k.SetValue("InstallLocation",root);
            k.SetValue("DisplayName",Product);k.SetValue("Publisher","LatticeMC Studio");
            k.SetValue("DisplayVersion",Build);k.SetValue("DisplayIcon","\""+Files.Child(root,Files.Launcher)+"\",0");
            k.SetValue("UninstallString","\""+helper+"\" --uninstall");
            k.SetValue("NoModify",1,RegistryValueKind.DWord);k.SetValue("NoRepair",1,RegistryValueKind.DWord);
            k.SetValue("EstimatedSize",(int)((Files.Index.Values.Sum(r=>r.Size)+Identity.Stub+1023)/1024),RegistryValueKind.DWord);
            if(prior==""||replaced!=null){
                string last=k.GetValue("Compute","auto") as string;
                k.SetValue("Compute",viewer?"":Compute.Allowed(last)?last:"auto");
            }
        }
        var problems=new List<string>();
        foreach(var item in new[]{MenuApp,MenuConfig,LinkOnDesktop}){
            if(item==LinkOnDesktop && !desktop)continue;
            try{
                if((item==LinkOnDesktop&&Desktop=="")||!Link(item,root,item==MenuConfig?"--manage":"--open",false,replaced))problems.Add(Path.GetFileNameWithoutExtension(item));
            }catch{problems.Add(Path.GetFileNameWithoutExtension(item));}
        }
        return problems.Count==0?"":"部分快捷方式未创建，可能已有同名项目或路径受限。可从安装目录运行「安装助手」。";
    }
    internal static bool HasRuntime(string root){
        string folder=Files.Target(root,false),exe=Files.Child(folder,Files.Launcher);
        Files.NoLinks(exe);
        Files.Need(File.Exists(exe)&&Files.Hash(exe)==Files.Index[Files.Launcher].Hash,"启动程序未通过核验，请重新安装。");
        try{
            using(var child=Process.Start(new ProcessStartInfo(exe,"--check-runtime"){UseShellExecute=false,WorkingDirectory=folder,CreateNoWindow=true}))
                return child!=null && child.WaitForExit(12000) && child.ExitCode==0;
        }catch{return false;}
    }
    internal void Launch(string root,bool viewer){
        string folder=Files.Target(root,false),exe=Files.Child(folder,Files.Launcher);
        Files.NoLinks(exe);
        Files.Need(File.Exists(exe)&&Files.Hash(exe)==Files.Index[Files.Launcher].Hash,"找不到已核验的启动程序，请重新安装。");
        string args=viewer?"--viewer":Opt(Selection(root));
        using(var child=Process.Start(new ProcessStartInfo(exe,args){UseShellExecute=false,WorkingDirectory=folder}))
            Files.Need(child!=null,"工作台未启动，请从安装目录手动打开。");
    }
    internal void Guide(string root){
        string name=Files.Child(root,Files.Guide);
        Files.NoLinks(name);Files.Need(Files.Hash(name)==Identity.Guide,"安装说明不完整。");
        using(var info=Process.Start(new ProcessStartInfo(name){UseShellExecute=true,WorkingDirectory=root})){}
    }
    // Lock the exact executable images. This also detects a surviving Python
    // service after the desktop window crashed, without enumerating or stopping
    // unrelated Python processes. An image mapped by Windows cannot be opened
    // for writing. Deny new readers until removal has finished deleting files.
    internal sealed class RemovalGuard:IDisposable {
        readonly Dictionary<string,FileStream> locks=new Dictionary<string,FileStream>(Files.CI);
        internal RemovalGuard(string root){
            try{
                foreach(string relative in new[]{Files.Launcher,"Desktop/python.exe"}){
                    string path=Files.Child(root,relative);
                    Files.NoLinks(path);
                    if(!Files.Exists(path))continue;
                    locks.Add(path,new FileStream(path,FileMode.Open,FileAccess.ReadWrite,FileShare.Delete));
                }
            }catch(Exception ex){
                Dispose();
                throw new InvalidOperationException("工作台或后台服务仍在运行，或无法确认文件未被占用。请重新打开本版工作台，等任务结束后退出本地服务，再重试。",ex);
            }
        }
        static bool DeleteVerified(FileStream stream,string expected){
            using(var hash=new SHA256Cng())
                if(Files.Hex(hash.ComputeHash(stream))!=expected)return false;
            // Do not release our no-write handle between hashing and deletion.
            File.Delete(stream.Name);
            return true;
        }
        internal bool DeleteUnchanged(string path,string expected){
            FileStream image;
            if(locks.TryGetValue(path,out image))return DeleteVerified(image,expected);
            using(var stream=new FileStream(path,FileMode.Open,FileAccess.Read,FileShare.Read|FileShare.Delete))
                return DeleteVerified(stream,expected);
        }
        public void Dispose(){foreach(var file in locks.Values)file.Dispose();locks.Clear();}
    }
    internal static void EnsureClosed(string root){
        using(new RemovalGuard(root)){}
    }
    internal void BeginRemoval(){
        string root=Location();
        Files.Need(root!="" && Files.CI.Equals(Files.Self,Files.Child(root,Files.Helper)),"请从 Windows「已安装的应用」或本版的安装助手卸载。");
        EnsureClosed(root);
        // The current executable cannot remove itself while Windows has it mapped.
        // Use a single private short-lived copy, never copy program inputs or user files.
        string tmp=Path.GetFullPath(Path.GetTempPath());
        Files.NoLinks(tmp);
        string dir=Files.Child(tmp,"LatticeMC-Uninstall-"+Guid.NewGuid().ToString("N"));
        Files.MakePrivate(dir);
        string copy=Files.Child(dir,Files.Helper);
        File.Copy(Files.Self,copy,false);
        Files.Need(Files.Hash(copy)==Files.Hash(Files.Self),"无法验证临时卸载助手。");
        using(var p=Process.Start(new ProcessStartInfo(copy,"--remove"){UseShellExecute=false,WorkingDirectory=dir}))
            Files.Need(p!=null,"无法打开卸载助手。");
    }
    internal void CheckedRootFromPackage(string root){
        var helper=Files.Child(root,Files.Helper);Files.NoLinks(helper);
        using(var exe=File.OpenRead(Files.Self))using(var h=new SHA256Cng()){
            var stub=Files.Hex(h.ComputeHash(new Segment(exe,0,Identity.Stub)));
            Files.Need(File.Exists(helper) && Files.Hash(helper)==stub,"已有安装记录，但助手与此文件不匹配。请从「已安装的应用」核对版本。");
        }
        Files.CheckExecutable(root);
    }
    internal string CheckedRoot(string source){
        string root=Location();
        Files.Need(root!=""&&Directory.Exists(root),"找不到安装位置。请核对安装记录。");
        using(var k=Registry.CurrentUser.OpenSubKey(Key))VerifyRecord(k,root);
        string helper=Files.Child(root,Files.Helper);
        Files.NoLinks(helper);
        Files.Need(File.Exists(helper) && new FileInfo(helper).Length==Identity.Stub && Files.Hash(helper)==Files.Hash(source),"无法核对安装助手。已保留现有安装。");
        return root;
    }
    internal int Remove(string source,Action<int,string> progress){
        string root=CheckedRoot(source);
        EnsureClosed(root);
        var pending=new Dictionary<string,string>(Files.CI);
        var list=Files.Index.Keys.Concat(new[]{Files.Guide,Files.Helper}).ToArray();
        long count=0;
        foreach(var name in list){
            string f=Files.Child(root,name);
            Files.NoLinks(f);
            if(!Files.Exists(f))continue;
            Files.Need(File.Exists(f),"安装路径有变化。已停止卸载。");
            string expected=name==Files.Helper?Files.Hash(source):name==Files.Guide?Identity.Guide:Files.Index[name].Hash;
            using(var check=new FileStream(f,FileMode.Open,FileAccess.Read,FileShare.Read|FileShare.Delete)){
                using(var h=new SHA256Cng()){
                    if(Files.Hex(h.ComputeHash(check))==expected)pending.Add(name,expected);
                }
            }
            count++;
            if(count%40==0)progress((int)(count*70/list.Length),"核对安装清单，保留新增或改动的文件");
        }
        progress(70,"已核对清单，正在复核程序占用情况");
        CheckedRoot(source);
        Files.Need(pending.ContainsKey(Files.Helper),"安装助手已变更。未删除程序。");
        using(var guard=new RemovalGuard(root)){
            int n=0;
            foreach(var name in list){
                string expected;
                if(!pending.TryGetValue(name,out expected))continue;
                string f=Files.Child(root,name);
                Files.NoLinks(f);
                bool removed=Files.Exists(f)&&guard.DeleteUnchanged(f,expected);
                Files.Need(removed||name!=Files.Helper,"安装助手已变更，已保留安装记录。");
                n++;
                if(n%50==0)progress(70+n*25/pending.Count,"复核并移除未改动的程序文件");
            }
        }
        foreach(var item in new[]{LinkOnDesktop,MenuApp,MenuConfig}){
            try{if(!String.IsNullOrEmpty(Path.GetDirectoryName(item)))Link(item,root,item==MenuConfig?"--manage":"--open",true);}catch{}
        }
        Files.RemoveEmpty(Start);
        using(var k=Registry.CurrentUser.OpenSubKey(Key))VerifyRecord(k,root);
        Registry.CurrentUser.DeleteSubKey(Key,false);
        Files.Prune(root,list);
        progress(100,"已卸载工作台");
        return Directory.Exists(root)?1:0;
    }
}
