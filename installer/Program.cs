using System;
using System.IO;
using System.Reflection;
using System.Linq;
using System.Threading;
using System.Windows.Forms;
using System.Security.Principal;

[assembly:AssemblyTitle("LatticeMC Studio 安装助手")]
[assembly:AssemblyDescription("晶格放疗科研工作台 · 本机安装与计算环境")]
[assembly:AssemblyProduct("LatticeMC Studio")]
[assembly:AssemblyVersion("0.15.0.3")]
[assembly:AssemblyFileVersion("0.15.0.3")]
[assembly:AssemblyInformationalVersion("0.15.0-rc3")]
internal static class Program {
    internal static string Advice(Exception e){
        if(e is InvalidOperationException || e is InvalidDataException)return e.Message;
        if(e is OperationCanceledException)return "已取消安装。";
        if(e is UnauthorizedAccessException)return "没有相应权限。请换到当前用户可以写入的本机目录。";
        if(e is System.ComponentModel.Win32Exception && ((System.ComponentModel.Win32Exception)e).NativeErrorCode==1223)
            return "已取消系统组件安装，仍可使用影像浏览。";
        if(e is IOException)return "无法读写文件。请检查可用空间、路径、安装包完整性，以及文件是否正在使用。";
        return "操作未完成，请核对本机环境和安装路径。  "+e.GetType().Name;
    }
    internal static void Alert(string text){
        MessageBox.Show(text,Installation.Product,MessageBoxButtons.OK,MessageBoxIcon.Warning);
    }
    internal static Wizard PackageWindow(Installation scope,Func<string> proposed){
        string existing=scope.Location();
        if(existing=="")return new Wizard(scope,proposed(),Page.Install);
        if(scope.NeedsRepair(existing)){
            string destination=Installation.RepairDirectory(proposed(),existing);
            scope.CheckRepair(existing,destination);
            return new Wizard(scope,destination,Page.Repair){RepairFrom=existing};
        }
        scope.CheckedRootFromPackage(existing);
        return new Wizard(scope,existing,Page.Manage);
    }
    [STAThread] public static int Main(string[] args){
        bool console=args.Length>0 && (args[0]=="--verify"||args[0]=="--extract");
        try{
            Installation.WindowsCheck();
            var scope=new Installation();
            if(console){
                var p=new Package(Files.Self,(n,text)=>{if(n%10==0)Console.WriteLine(n+"% "+text);},CancellationToken.None);
                if(args.Length==1 && args[0]=="--verify")p.Check();
                else if(args.Length==2 && args[0]=="--extract")p.Extract(args[1]);
                else throw new InvalidOperationException("请使用 --verify 或 --extract 及新的完整安装路径。");
                return 0;
            }
            Application.EnableVisualStyles();
            Application.SetCompatibleTextRenderingDefault(false);
            Application.SetUnhandledExceptionMode(UnhandledExceptionMode.CatchException);
            Application.ThreadException+=(s,e)=>Alert(Advice(e.Exception));
            var action=args.Length==0?"":args[0];
            Files.Need(args.Length<=1 && new[]{"","--manage","--open","--uninstall","--remove"}.Contains(action),"安装助手参数无效。");
            long size=new FileInfo(Files.Self).Length;
            bool stub=size==Identity.Stub && Files.CI.Equals(Path.GetFileName(Files.Self),Files.Helper);
            Files.Need(stub||size==Files.Total,"安装包不完整。请重新取得完整安装包。");
            Files.Need(stub||action=="","请从安装后的开始菜单配置环境。");
            if(action=="--open"){
                Files.Need(Files.CI.Equals(scope.Location(),Files.Home),"找不到对应的工作台安装记录。");
                scope.Launch(Files.Home,false);return 0;
            }
            if(action=="--uninstall"){scope.BeginRemoval();return 0;}
            var sid=WindowsIdentity.GetCurrent().User.Value;
            using(var mutex=new Mutex(false,@"Local\LatticeMC-Studio-RC3-Setup-"+sid)){
                bool locked=false;
                try{locked=mutex.WaitOne(action=="--remove"?9000:0);}catch(AbandonedMutexException){locked=true;}
                Files.Need(locked,"已经打开了一个安装或配置窗口，请先完成该操作。");
                try{
                    if(action=="--remove"){
                        string root=scope.CheckedRoot(Files.Self);
                        Files.Need(!Files.CI.Equals(root,Files.Home),"请从已安装的应用中启动卸载。");
                        Application.Run(new Wizard(scope,root,Page.Remove));return 0;
                    }
                    if(stub){
                        var existing=scope.Location();
                        Files.Need(existing==""||Files.CI.Equals(existing,Files.Home),"计算环境已绑定另一处同版本安装。请从开始菜单打开。");
                        Files.CheckExecutable(Files.Home);
                        Application.Run(new Wizard(scope,Files.Home,existing!=""?Page.Manage:Page.Attach));return 0;
                    }
                    Application.Run(PackageWindow(scope,Installation.DefaultDirectory));
                }finally{mutex.ReleaseMutex();}
            }
            return 0;
        }catch(Exception e){
            if(console)Console.Error.WriteLine(Advice(e));else Alert(Advice(e));
            return 1;
        }
    }
}
