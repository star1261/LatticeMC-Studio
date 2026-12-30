using System;
using System.IO;
using System.Diagnostics;
using System.Drawing;
using System.Text;
using System.Linq;
using System.Collections.Generic;
using System.Threading;
using System.Windows.Forms;
using Microsoft.Win32;
internal static class QA {
    static string Out {get{return TestScope.Proof;}}
    static string Sandbox {get{return TestScope.Sandbox;}}
    static string FakeKey {get{return TestScope.Key;}}
    static int n=0;
    static void Check(bool ok,string name){
        Files.Need(ok,"FAIL "+name);n++;Console.WriteLine("PASS "+name);
    }
    static void Reject(Action a,string name){
        try{a();}catch{Check(true,"rejected "+name);return;}throw new Exception("accepted "+name);
    }
    static void Draw(Wizard ui,string name){
        if(!ui.Visible){ui.ShowInTaskbar=false;ui.Opacity=0;ui.StartPosition=FormStartPosition.Manual;ui.Location=new Point(-22000,-22000);ui.Show();}
        Application.DoEvents();ui.Refresh();Application.DoEvents();
        using(var b=new Bitmap(ui.Width,ui.Height)){
            ui.DrawToBitmap(b,new Rectangle(0,0,b.Width,b.Height));
            Files.Need(b.GetPixel(ui.Px(20),ui.Px(60)).R<100 && Enumerable.Range(ui.Px(92),ui.Px(315)).Any(y=>Enumerable.Range(ui.Px(32),ui.Px(308)).Where(x=>x%4==0).Any(x=>b.GetPixel(x,y).R<140)),"empty render "+name);
            b.Save(Path.Combine(Out,name+".png"));
        }
    }
    static void Render(){
        Application.EnableVisualStyles();Application.SetCompatibleTextRenderingDefault(false);
        foreach(float scale in new[]{1f,1.25f,1.5f,2f}){
            var tag=((int)(scale*100)).ToString();
            var scope=new Installation(FakeKey,Path.Combine(Sandbox,"Desktop"),Path.Combine(Sandbox,"Programs"));
            using(var w=new Wizard(scope,Path.Combine(Sandbox,Installation.PathLeaf),Page.Install,scale)){
                Draw(w,"install"+tag);
                w.ProgressView("正在安装工作台","操作只涉及这个版本的文件和当前用户的启动入口。",true);
                w.Step(67,"安装 Geant4 公开物理资源");Draw(w,"progress"+tag);
                w.Outcome(new Finding(Situation.Ready,"Ubuntu-24.04","计算依赖检查通过","Ubuntu-24.04   ·   Ubuntu 24.04 x64   ·   WSL 2\n工作台启动后会再检查计算引擎和显卡。","打开工作台"));Draw(w,"ready"+tag);
                w.Outcome(new Finding(Situation.NeedPackages,"Ubuntu-24.04","需要补充 Ubuntu 运行库","Ubuntu-24.04 缺少 python3、libc-bin、libgomp1、libxerces-c3.2t64。确认后从该系统的软件源安装。","安装运行库"));Draw(w,"deps"+tag);
                w.BrowsePage();Draw(w,"viewer"+tag);w.AwaitSystem(false);Draw(w,"reboot"+tag);
                w.RemovePage();Draw(w,"remove"+tag);
            }
        }
        Check(true,"render 7 states at 100/125/150/200 percent");
    }
    static string Good="python3=installed\nlibc-bin=installed\nlibgomp1=installed\nlibxerces-c3.2t64=installed\n";
    static CommandResult R(string s){return new CommandResult(0,s);}
    static CommandResult Bad(){return new CommandResult(1,"");}
    static void RunningImages(){
        string root=Path.Combine(Sandbox,"held");
        string other=Path.Combine(Sandbox,"unrelated");
        Directory.CreateDirectory(other);
        foreach(string name in new[]{Files.Launcher,"Desktop/python.exe"}){
            string exe=Files.Child(root,name);
            Directory.CreateDirectory(Path.GetDirectoryName(exe));
            File.Copy(Files.Self,exe,false);
            var start=new ProcessStartInfo(exe,"hold"){
                UseShellExecute=false,WorkingDirectory=root,CreateNoWindow=true,
                RedirectStandardInput=true,RedirectStandardOutput=true};
            using(var child=Process.Start(start)){
                try{
                    var line=child.StandardOutput.ReadLineAsync();
                    Check(line.Wait(20000)&&line.Result=="READY","started isolated "+name);
                    Reject(()=>Installation.EnsureClosed(root),"running "+name);
                    Installation.EnsureClosed(other);
                    Check(!child.HasExited,"unrelated installation left alone");
                }finally{
                    child.StandardInput.Close();
                    Files.Need(child.WaitForExit(20000),"temporary process failed to close");
                }
            }
            Installation.EnsureClosed(root);
            using(var held=new FileStream(exe,FileMode.Open,FileAccess.Read,FileShare.Read))
                Reject(()=>Installation.EnsureClosed(root),"unknown file occupancy");
            using(new Installation.RemovalGuard(root))
                Reject(()=>File.OpenRead(exe).Dispose(),"concurrent launch during removal");
        }
    }
    static void Mock(){
        Check(new Compute((a,t)=>{throw new Exception();},false).Inspect().State==Situation.MissingTool,"no tool");
        Check(new Compute((a,t)=>Bad(),true).Inspect().State==Situation.NeedWsl,"no WSL");
        Check(new Compute((a,t)=>a=="--version"?R("WSL version 2"):Bad(),true).Inspect().State==Situation.NeedUbuntu,"WSL installed but empty");
        Check(new Compute((a,t)=>R(""),true).Inspect().State==Situation.NeedUbuntu,"no Linux");
        Check(new Compute((a,t)=>new CommandResult(-2,""),true).Inspect().State==Situation.Failed,"probe timeout");
        Check(Compute.Decode(Encoding.Unicode.GetBytes("Ubuntu-24.04\r\n"))=="Ubuntu-24.04\r\n","UTF16");
        Check(Compute.Decode(Encoding.UTF8.GetBytes("运行中"))=="运行中","UTF8");
        Reject(()=>Compute.Prefix("Ubuntu -u root",true),"not an approved distro");
        Reject(()=>new Compute((a,t)=>Bad(),true).Inspect("bad"),"unsupported manual selection");
        Check(Installation.ChooseDirectory("preferred","local",p=>false)=="local","read-only drive falls back");
        Check(Installation.ChooseDirectory("preferred","local",p=>true)=="preferred","writable drive preferred");
        string emptyPath=Path.Combine(Sandbox,"not-created");
        Check(Installation.CanCreate(emptyPath)&&!Directory.Exists(emptyPath)&&!Directory.GetDirectories(Sandbox,".lmc-probe-*").Any(),"write probe cleaned");
        Check(!Installation.CanCreate(Sandbox),"write probe never reuses existing target");
        RunningImages();
        foreach(var scenario in new[]{"v1","old","inited","missing","aptfailure","fixed","multi","ready","wrongarch","aptfailed","libs"}){
            string names=scenario=="multi"?"Ubuntu-24.04\nUbuntu\nG4-Ubuntu\n":"Ubuntu-24.04\n";
            var calls=new List<string>();bool done=false;
            var probe=new Compute((a,t)=>{
                calls.Add(a);
                if(a=="--list --quiet")return R(names);
                if(a=="--list --verbose")return R(" NAME STATE VERSION\r\n* Ubuntu-24.04    正在运行    "+(scenario=="v1"?"1":"2")+"\r\n  Ubuntu   Stopped   2\r\n  G4-Ubuntu   Running    2\r\n");
                if(a.Contains("/usr/bin/cat"))return scenario=="inited"?Bad():R("ID=ubuntu\nVERSION_ID=\""+((scenario=="multi"&&!a.Contains("G4-Ubuntu"))||scenario=="old"?"22.04":"24.04")+"\"\n");
                if(a.Contains("uname"))return R(scenario=="wrongarch"?"arm64":"x86_64");
                if(a.Contains("dpkg-query"))return !done&&(scenario=="missing"||scenario.StartsWith("apt")||scenario=="fixed")?new CommandResult(1,Good.Replace("libgomp1=installed","")):R(Good);
                if(a.Contains("apt-get")){
                    if(!a.StartsWith(Compute.Prefix("Ubuntu-24.04",true))||t!=-1)throw new Exception("invalid Linux invocation");
                    if(a.Contains("update"))return scenario=="aptfailure"?Bad():R("");
                    if(!a.EndsWith("--no-remove --no-upgrade -y install libgomp1"))throw new Exception("invalid package invocation");
                    done=true;return scenario=="aptfailed"?Bad():R("");
                }
                if(a.Contains("/usr/bin/python3"))return scenario=="libs"?Bad():R("READY\n");
                throw new Exception("unexpected "+a);
            },true);
            Finding s=probe.Inspect();
            Check(!calls.Any(x=>x.Contains("--user root")||x.Contains("apt-get")||x.Contains("--install")),"read only "+scenario);
            if(scenario=="v1"||scenario=="old"||scenario=="wrongarch")Check(s.State==Situation.Incompatible,scenario);
            else if(scenario=="inited")Check(s.State==Situation.Initialize,scenario);
            else if(scenario=="libs")Check(s.State==Situation.Failed,scenario);
            else if(scenario=="multi"){
                Check(s.State==Situation.Ready && s.Distribution=="G4-Ubuntu","skip incompatible");
                calls.Clear();
                Check(probe.Inspect("Ubuntu-24.04").State==Situation.Incompatible,"pinned incompatible system does not switch");
                Check(!calls.Any(a=>a.Contains("G4-Ubuntu")),"pinned mode probes only selection");
                Check(probe.Inspect("G4-Ubuntu").State==Situation.Ready,"pinned compatible system");
            }
            else if(scenario=="missing")Check(s.State==Situation.NeedPackages && s.Detail.Contains("libgomp1"),"identify missing package");
            else if(scenario.StartsWith("apt")||scenario=="fixed"){
                var final=probe.Packages(s,text=>{});
                Check(final.State==(scenario=="fixed"?Situation.Ready:Situation.Failed),scenario);
                Check(calls.Count(x=>x.Contains("apt-get"))==(scenario=="aptfailure"?1:2),scenario+" bounded");
            }else Check(s.State==Situation.Ready,scenario);
        }
        var basePath=Path.Combine(Sandbox,"Test");
        var drive=Path.GetPathRoot(Sandbox);
        foreach(string bad in new[]{drive,@"..\test",@"\\server\folder",drive+@"Windows\..\dst",
                drive+@"test\aux",drive+@"Data\bad.",drive+@"LatticeMC-Data\private",
                Sandbox,basePath+new string('a',114)})
            Reject(()=>Files.Target(bad,true),"unsafe target");
        Reject(()=>Files.Child(Sandbox,@"..\file"),"parent traversal");
        Check(Files.Index.Count==Identity.ExpectedFiles,"inventory");
        using(var b=new MemoryStream(new byte[]{0,1,2,3,4}))using(var p=new Segment(b,1,2)){
            Check(p.ReadByte()==1&&p.ReadByte()==2&&p.ReadByte()==-1,"bounded archive");
            Reject(()=>p.Seek(3,SeekOrigin.Begin),"segment overflow");
        }
    }
    static void Real(){
        var c=new Compute();var state=c.Inspect();
        Console.WriteLine("actual "+state.State+" "+state.Distribution+" "+state.Detail);
        Check(state.State!=Situation.Ready || Compute.Allowed(state.Distribution),"real WSL probe only selects approved distributions");
    }
    static void Abort(string setup,int after){
        var target=Path.Combine(Sandbox,"Abort"+after);
        var initial=Directory.GetDirectories(Sandbox,".lmc-*").Length;
        var c=new CancellationTokenSource();bool seen=false;
        try{new Package(setup,(num,text)=>{if(num>=after)c.Cancel();},c.Token).Extract(target);}
        catch(OperationCanceledException){seen=true;}
        Check(seen&&!Directory.Exists(target)&&Directory.GetDirectories(Sandbox,".lmc-*").Length==initial,"cancel "+after+" rollback");
    }
    static void Repair(Installation s,string root){
        // This key was created only for this run. Simulate the old app being
        // moved, then a missing helper with unrelated files still in place.
        string prior=Path.Combine(Sandbox,"试装 01");
        Files.Need(!Files.Exists(prior)&&s.Key==FakeKey,"isolated stale record");
        string owner;
        using(var key=Registry.CurrentUser.OpenSubKey(FakeKey,true)){
            owner=(string)key.GetValue("StudioSetup");
            key.SetValue("InstallLocation",prior);
            key.SetValue("UninstallString","\""+Path.Combine(prior,Files.Helper)+"\" --uninstall");
        }
        try{
            Check(s.NeedsRepair(prior),"missing installation detected");
            s.SetChoice(prior,"");
            using(var wizard=Program.PackageWindow(s,()=>prior)){
                wizard.ShowInTaskbar=false;wizard.Opacity=0;wizard.StartPosition=FormStartPosition.Manual;
                wizard.Location=new Point(-22000,-22000);wizard.Show();Application.DoEvents();
                var controls=wizard.Controls.OfType<Panel>().SelectMany(p=>p.Controls.Cast<Control>()).ToList();
                Check(wizard.RepairFrom==prior&&controls.Any(c=>c.Text=="确认重装"),"missing record opens explicit repair wizard");
                Check(!controls.OfType<CheckBox>().Single(c=>c.Text=="安装后检查计算环境").Checked,"repair respects viewer preference");
                controls.OfType<Button>().Single(b=>b.Text=="取消").PerformClick();
                Check(!wizard.Visible&&s.Location()==prior&&!Directory.Exists(prior),"cancel repair leaves old registration");
            }
            Reject(()=>s.CheckRepair(prior,prior),"repair into old folder");
            Reject(()=>s.CheckRepair(prior,Path.Combine(prior,"child")),"repair inside old folder");
            string suggestion=Installation.RepairDirectory(prior,prior);
            Check(Installation.Separate(prior,suggestion)&&!Files.Exists(suggestion),"fresh repair suggestion");
            Directory.CreateDirectory(prior);
            string marker=Path.Combine(prior,"保留文件.txt"),helper=Path.Combine(prior,Files.Helper);
            File.WriteAllText(marker,"KEEP");
            Check(s.NeedsRepair(prior),"missing helper detected");
            File.WriteAllText(helper,"other");
            Reject(()=>s.Register(root,true,false,prior),"existing replacement helper");
            Check(File.ReadAllText(helper)=="other","replacement helper left unchanged");
            File.Delete(helper);
            using(var key=Registry.CurrentUser.OpenSubKey(FakeKey,true))key.SetValue("StudioSetup","unrelated");
            Reject(()=>s.NeedsRepair(prior),"unrelated owner");
            using(var key=Registry.CurrentUser.OpenSubKey(FakeKey,true))key.SetValue("StudioSetup",owner);
            Check(Installation.Link(s.MenuApp,root,"--open",true)&&Installation.Link(s.MenuApp,prior,"--open",false),"stale menu fixture");
            s.SetChoice(prior,"G4-Ubuntu");
            s.Register(root,true,false,prior);
            Check(s.Location()==root&&s.Selection(root)=="G4-Ubuntu"&&File.ReadAllText(marker)=="KEEP","repair retained old files and explicit choice");
            Check(Installation.Link(s.MenuApp,root,"--open",false),"rebound owned menu only");
        }finally{
            using(var key=Registry.CurrentUser.OpenSubKey(FakeKey,true)){
                if(key!=null&&(string)key.GetValue("InstallLocation")==prior){
                    key.SetValue("StudioSetup",owner);key.SetValue("InstallLocation",root);
                    key.SetValue("UninstallString","\""+Path.Combine(root,Files.Helper)+"\" --uninstall");
                }
            }
        }
    }
    static void Integrate(string root,string helper,bool preserve){
        root=Files.Target(root,false);
        Files.Need(Path.GetDirectoryName(root)==Sandbox && Path.GetFileName(root).StartsWith("试装 "),"QA root only");
        Files.Need(Path.GetDirectoryName(helper)==Sandbox,"QA stub only");
        string menu=Path.Combine(Sandbox,"测试入口"),desk=Path.Combine(Sandbox,"测试桌面");
        var s=new Installation(FakeKey,desk,menu);
        Check(s.Location()=="","no pre-existing test record");
        try{
            if(preserve){
                Directory.CreateDirectory(desk);
                using(var own=File.Open(s.LinkOnDesktop,FileMode.CreateNew))own.WriteByte(48);
            }
            string issue=s.Register(root,true,false);
            Check(preserve?issue!="":issue=="","shortcut collision protection");
            Check(File.Exists(s.MenuApp)&&File.Exists(s.MenuConfig)&&File.Exists(s.LinkOnDesktop),"Windows links in private test folder");
            Check(Installation.Link(s.MenuApp,root,"--open",false)&&Installation.Link(s.MenuConfig,root,"--manage",false),"shortcut target and arguments");
            using(var k=Registry.CurrentUser.OpenSubKey(FakeKey)){
                Check((string)k.GetValue("UninstallString")=="\""+Path.Combine(root,Files.Helper)+"\" --uninstall","uninstall registration");
            }
            Check(s.Location()==root&&!s.NeedsRepair(root),"registration");
            Check(s.Selection(root)=="auto"&&Installation.Opt(s.Selection(root))=="","automatic launch");
            if(preserve)Repair(s,root);
            s.SetChoice(root,"auto");Check(s.Selection(root)=="auto","saved automatic choice");
            s.SetChoice(root,"G4-Ubuntu");Check(Installation.Opt(s.Selection(root))=="--wsl G4-Ubuntu","saved choice");
            s.SetChoice(root,"");Check(Installation.Opt(s.Selection(root))=="--viewer","viewer choice");
            s.Register(root,true,false);
            Check(s.Selection(root)=="","offline shortcut restoration retains mode");
            Reject(()=>s.SetChoice(root,"Unapproved"),"unapproved environment");
            Reject(()=>Files.Target(root,true),"existing install");
            string marker=Path.Combine(root,"用户 新增.txt"),changed=Path.Combine(root,Files.Guide);
            if(preserve){
                File.WriteAllText(marker,"SENTINEL");
                File.AppendAllText(changed,"changed");
            }
            using(var held=File.Open(Files.Child(root,"Desktop/python.exe"),FileMode.Open,FileAccess.Read,FileShare.Read))
                Reject(()=>s.Remove(helper,(num,status)=>{}),"uninstall while backend is held");
            Check(s.Location()==root&&File.Exists(s.MenuApp)&&Files.Index.Keys.All(k=>File.Exists(Files.Child(root,k))),"busy uninstall did not remove any file");
            bool edited=false;
            string late=Files.Child(root,Files.Index.Keys.First(k=>k.StartsWith("Studio/")));
            int left=s.Remove(helper,(num,status)=>{
                if(preserve&&!edited&&num==70){
                    File.AppendAllText(late,"edited while removing");
                    edited=true;
                }
            });
            Check(!File.Exists(s.MenuApp)&&!File.Exists(s.MenuConfig)&&s.Location()=="","remove registered items");
            if(preserve){
                Check(left==1&&File.ReadAllText(marker)=="SENTINEL"&&File.ReadAllText(changed).EndsWith("changed")&&Directory.GetFiles(root).Length==2,"keep user files and changed file");
                Check(edited&&File.ReadAllText(late).EndsWith("edited while removing"),"preserve files edited after inventory check");
                Check(File.Exists(s.LinkOnDesktop)&&File.ReadAllBytes(s.LinkOnDesktop).SequenceEqual(new byte[]{48}),"preserve other link");
                File.Delete(s.LinkOnDesktop);
            }else Check(left==0&&!Directory.Exists(root)&&!File.Exists(s.LinkOnDesktop),"clean removal");
        }finally{
            using(var key=Registry.CurrentUser.OpenSubKey(FakeKey)){
                if(key!=null&&((string)key.GetValue("InstallLocation"))!=root)throw new Exception("unexpected test install");
            }
            Registry.CurrentUser.DeleteSubKey(FakeKey,false);
            Files.RemoveEmpty(desk);Files.RemoveEmpty(menu);
        }
    }
    [STAThread] public static int Main(string[] args){
        if(args.Length==1&&args[0]=="hold"){
            Console.WriteLine("READY");
            Console.In.ReadLineAsync().Wait(30000);return 0;
        }
        Console.OutputEncoding=Encoding.UTF8;
        try{
            Installation.WindowsCheck();
            if(args[0]=="check"){Mock();Render();Real();}
            else if(args[0]=="mock")Mock();
            else if(args[0]=="render")Render();
            else if(args[0]=="wsl")Real();
            else if(args[0]=="cancel")Abort(args[1],Int32.Parse(args[2]));
            else if(args[0]=="reg")Integrate(args[1],args[2],args[3]=="preserve");
            else throw new ArgumentException("Unknown test");
            Console.WriteLine("passed "+n+" assertions");return 0;
        }catch(Exception ex){Console.Error.WriteLine(ex);return 1;}
    }
}
