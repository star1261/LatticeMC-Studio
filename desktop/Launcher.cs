using System;
using System.IO;
using System.Drawing;
using System.Diagnostics;
using System.Security.Cryptography;
using System.Security.Principal;
using System.Text;
using System.Linq;
using System.Threading;
using System.Threading.Tasks;
using System.Windows.Forms;
using System.Text.RegularExpressions;
using Microsoft.Web.WebView2.Core;

internal static partial class Starter {
    static void VerifyNative(){
        for(int i=0;i<BuildIdentity.Native.GetLength(0);i++){
            string name=BuildIdentity.Native[i,0],p=Path.Combine(Base,name.Replace('/','\\'));
            Safety(File.Exists(p) && (File.GetAttributes(p)&FileAttributes.ReparsePoint)==0 &&
                (File.GetAttributes(Path.GetDirectoryName(p))&FileAttributes.ReparsePoint)==0 &&
                Hash(p)==BuildIdentity.Native[i,1],"桌面组件缺失或已变更，请从完整安装包重新安装。\n"+name);
        }
    }
    internal static string Id(string text){
        using(var sha=new SHA256Cng())return BitConverter.ToString(sha.ComputeHash(Encoding.UTF8.GetBytes(text))).Replace("-","");
    }
    internal static string Folder(string parent,string leaf){
        string dir=Path.Combine(parent,leaf);
        Directory.CreateDirectory(dir);
        Safety((File.GetAttributes(dir)&FileAttributes.ReparsePoint)==0,"工作目录不能是重定向目录。");
        return dir;
    }
    internal static void Warn(string msg){
        MessageBox.Show(msg,"LatticeMC Studio · 桌面版",MessageBoxButtons.OK,MessageBoxIcon.Information);
    }
    static bool WebRuntime(){
        foreach(string name in new[]{"WEBVIEW2_ADDITIONAL_BROWSER_ARGUMENTS","WEBVIEW2_BROWSER_EXECUTABLE_FOLDER","WEBVIEW2_USER_DATA_FOLDER","WEBVIEW2_RELEASE_CHANNEL_PREFERENCE","WEBVIEW2_WAIT_FOR_SCRIPT_DEBUGGER","WEBVIEW2_PIPE_FOR_SCRIPT_DEBUGGER","WEBVIEW2_CHANNEL_SEARCH_KIND","WEBVIEW2_RELEASE_CHANNELS"})
            Environment.SetEnvironmentVariable(name,null);

        try{
            CoreWebView2Environment.SetLoaderDllFolderPath(Base);
            string version=CoreWebView2Environment.GetAvailableBrowserVersionString();
            int major;
            return version!=null && Int32.TryParse(version.Split('.')[0],out major) && major>=120;
        }catch{return false;}
    }
    static bool EnsureRuntime(){
        if(WebRuntime())return true;
        if(MessageBox.Show("需要 Microsoft Edge WebView2 运行时才能显示独立窗口。\n\n现在启动微软安装程序并联网安装或更新吗？也可取消，稍后由管理员安装 Evergreen 运行时。",Title,
                MessageBoxButtons.OKCancel,MessageBoxIcon.Information,MessageBoxDefaultButton.Button2)!=DialogResult.OK)return false;
        VerifyNative();
        string setup=Path.Combine(Base,"Runtime","MicrosoftEdgeWebview2Setup.exe");
        using(var installer=Process.Start(new ProcessStartInfo(setup,"/install"){UseShellExecute=true,WorkingDirectory=Path.GetDirectoryName(setup)})){
            if(installer!=null)installer.WaitForExit();
        }
        if(WebRuntime())return true;
        Warn("未检测到可用的 WebView2 运行时。请在微软安装程序结束后重开工作台。");return false;
    }
    static int Run(){
        Safety(Environment.Is64BitOperatingSystem && Base.Length<=140 && Regex.IsMatch(Base,@"^[A-Za-z]:\\"),"请使用较短的本机路径和 64 位 Windows。");
        VerifyNative();
        if(Verify){VerifyFiles();return 0;}
        if(!Hidden){
            Application.EnableVisualStyles();Application.SetCompatibleTextRenderingDefault(false);
            if(!EnsureRuntime())return 3;
        }
        LoadComputeChoice();
        Data=ChooseData();
        if(String.IsNullOrEmpty(Data))return 0;
        string temporary=Folder(Data,"temporary");
        if(Hidden){
            VerifyFiles();
            using(var service=new EngineHost(Base,Data,temporary,Distro,Index,View)){
                service.Start(false);
                return service.Wait();
            }
        }
        string tag=@"Local\LatticeMC-RC3-"+Id(Data.ToUpperInvariant()+"|"+WindowsIdentity.GetCurrent().User.Value).Substring(0,32);
        using(var focus=new EventWaitHandle(false,EventResetMode.AutoReset,tag+"-activate"))
        using(var gate=new Mutex(false,tag+"-desktop")){
            bool mine=false;
            try{mine=gate.WaitOne(0);}catch(AbandonedMutexException){mine=true;}
            string modeTag=tag+"-mode-"+EngineHost.Mode(Distro,Index,View);
            if(!mine){
                focus.Set();
                EventWaitHandle existing;
                if(EventWaitHandle.TryOpenExisting(modeTag,out existing))existing.Dispose();
                else Warn("此资料目录已有打开的工作台。本次计算环境或显卡选择没有生效。请保存编辑，退出原窗口后重开。");
                return 0;
            }
            try{
                Environment.SetEnvironmentVariable("TEMP",temporary);Environment.SetEnvironmentVariable("TMP",temporary);
                using(var backend=new EngineHost(Base,Data,temporary,Distro,Index,View,tag+"-mode-"))
                using(var app=new DesktopSession(backend,focus,Folder(temporary,"WebView2-RC3"),View)){
                    app.Verify=VerifyFiles;
                    Application.Run(app.Main);
                    return app.Result;
                }
            }finally{gate.ReleaseMutex();}
        }
    }
    [STAThread] public static int Main(string[] args){
        Hidden=args.Contains("--no-browser")||args.Contains("--check")||args.Contains("--check-runtime");
        try{
            if(args.Length==1 && args[0]=="--check-runtime"){VerifyNative();return WebRuntime()?0:3;}
            for(int i=0;i<args.Length;i++){
                string a=args[i];
                if(a=="--no-browser")continue;
                if(a=="--check"){Verify=true;continue;}
                if(a=="--viewer"){View=true;continue;}
                if(a=="--wsl" && i+1<args.Length){Distro=args[++i];continue;}
                if(a=="--data" && i+1<args.Length){Data=args[++i];continue;}
                if(a=="--gpu" && i+1<args.Length){Index=args[++i];gpuSpecified=true;continue;}
                throw new InvalidOperationException("启动参数有误，请查看使用说明。");
            }
            Safety(Regex.IsMatch(Index,@"\A(?:0|[1-9][0-9]?)\z"),"显卡编号应为 0 至 99。");
            Safety(Distro==""||Regex.IsMatch(Distro,@"\A[A-Za-z0-9][A-Za-z0-9._-]{0,62}\z"),"请检查 WSL 发行版名。");
            return Run();
        }catch(Exception e){
            string msg=e is InvalidOperationException?e.Message:"工作台未能启动。请检查程序、资料目录和 WebView2 运行时。\n"+e.GetType().Name;
            if(Hidden)Console.Error.WriteLine(msg);else Warn(msg);
            return 1;
        }
    }
}
