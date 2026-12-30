// In-process form test. Load our sealed installer, use a dedicated temporary registry key
// and two sandbox folders instead of the user's Programs and Desktop directories.
using System;
using System.IO;
using System.Reflection;
using System.Drawing;
using System.Linq;
using System.Threading;
using System.Diagnostics;
using System.Windows.Forms;
using System.Collections.Generic;
using Microsoft.Win32;
class Journey {
    static readonly string Sandbox=TestScope.Sandbox, Proof=TestScope.Proof, TestKey=TestScope.Key;
    static string Target,Desk,Menu,Mode;
    static int checks;
    static readonly BindingFlags Access=BindingFlags.Public|BindingFlags.NonPublic|BindingFlags.Instance;
    static readonly Stopwatch timer=Stopwatch.StartNew();
    static void Must(bool good,string note){
        if(!good)throw new InvalidOperationException(note);
        Console.WriteLine("{0,6:0.00}s  OK  {1}",timer.Elapsed.TotalSeconds,note);checks++;
    }
    static IEnumerable<Control> Controls(Control c){
        foreach(Control k in c.Controls){yield return k;foreach(var o in Controls(k))yield return o;}
    }
    static string Await(Form f,params string[] names){
        long start=timer.ElapsedMilliseconds;
        while(timer.ElapsedMilliseconds-start<120000){
            Application.DoEvents();
            var page=Controls(f).Select(x=>x.Text).FirstOrDefault(t=>names.Contains(t));
            if(page!=null){Must(true,"page "+page);return page;}
            Thread.Sleep(18);
        }
        throw new InvalidOperationException("timed out "+String.Join(" or ",names)+" | "+String.Join(", ",Controls(f).Select(x=>x.Text)));
    }
    static void Click(Form f,string name){
        var b=Controls(f).OfType<Button>().Single(x=>x.Text==name);Must(b.Enabled,"button "+name);b.PerformClick();
    }
    static Form Get(string exe,string page){
        var a=Assembly.LoadFile(exe);
        object scope=Activator.CreateInstance(a.GetType("Installation"),Access,null,new object[]{TestKey,Desk,Menu},null);
        var status=Enum.Parse(a.GetType("Page"),page);
        var ui=(Form)Activator.CreateInstance(a.GetType("Wizard"),Access,null,new object[]{scope,Target,status,1.25f,null},null);
        ui.ShowInTaskbar=false;ui.Opacity=0;ui.StartPosition=FormStartPosition.Manual;ui.Location=new Point(-22000,-22000);ui.Show();
        Application.DoEvents();return ui;
    }
    static void Photo(Form f,string name){
        Application.DoEvents();
        using(var img=new Bitmap(f.Width,f.Height)){
            f.DrawToBitmap(img,new Rectangle(0,0,img.Width,img.Height));
            img.Save(Path.Combine(Proof,"actual-"+Mode+"-"+name+".png"));
        }
    }
    static void Install(string setup,bool full){
        Must(!Directory.Exists(Target)&&Registry.CurrentUser.OpenSubKey(TestKey)==null,"empty sandbox");
        using(var ui=Get(setup,"Install")){
            var boxes=Controls(ui).OfType<CheckBox>().ToArray();Must(boxes.Length==2&&boxes.All(c=>c.Checked),"defaults");
            if(!full)foreach(var b in boxes)b.Checked=false;
            Photo(ui,"before");
            Click(ui,"开始安装");Await(ui,"正在安装工作台");
            bool ready=full && Await(ui,"计算依赖检查通过","工作台已安装，计算环境待配置")=="计算依赖检查通过";
            if(!full)Await(ui,"计算环境可稍后配置");
            Photo(ui,"done");
            Must(File.Exists(Path.Combine(Target,"LatticeMC Studio.exe"))&&File.Exists(Path.Combine(Target,"安装助手.exe")),"programs");
            Must(File.Exists(Path.Combine(Desk,"LatticeMC Studio 0.15 RC3.lnk"))==full,"desktop choice");
            Must(Directory.GetFiles(Menu,"*.lnk",SearchOption.AllDirectories).Length==2,"Start menu links");
            using(var k=Registry.CurrentUser.OpenSubKey(TestKey)){
                Must(k!=null&&(string)k.GetValue("InstallLocation")==Target,"custom install folder");
                string selected=(string)k.GetValue("Compute");
                Must(selected==(full?"auto":""),"automatic or viewer mode persisted");
                Must((string)k.GetValue("UninstallString")=="\""+Path.Combine(Target,"安装助手.exe")+"\" --uninstall","uninstaller location");
            }
            Click(ui,full&&!ready?"稍后配置":"完成");Must(!ui.Visible,"finish");
        }
    }
    static string Choice(){
        using(var key=Registry.CurrentUser.OpenSubKey(TestKey))return (string)key.GetValue("Compute");
    }
    static void Manage(){
        string selected=Choice();
        using(var ui=Get(Path.Combine(Target,"安装助手.exe"),"Manage")){
            Await(ui,"计算依赖检查通过","工作台已安装，计算环境待配置","计算环境可稍后配置");
            Photo(ui,"manage");
            Must(Controls(ui).Any(x=>x.Text=="恢复快捷方式"),"recreate links availability");
            Must(Choice()==selected,"manage does not silently switch mode");
            Click(ui,"切换环境");Await(ui,"选择启动方式");
            var box=Controls(ui).OfType<ComboBox>().Single();
            Must(box.Items.Count==5 && box.SelectedIndex==(selected=="auto"?1:0),"all launch modes");
            box.SelectedIndex=0;
            Click(ui,"保存选择");Await(ui,"计算环境可稍后配置");
            Must(Choice()=="" && Controls(ui).Any(x=>x.Text=="恢复快捷方式"),"offline choice and shortcut repair");
            Click(ui,"切换环境");Await(ui,"选择启动方式");
            Controls(ui).OfType<ComboBox>().Single().SelectedIndex=1;
            Click(ui,"保存选择");
            bool ready=Await(ui,"计算依赖检查通过","工作台已安装，计算环境待配置")=="计算依赖检查通过";
            Must(Choice()=="auto","automatic choice survives detection");
            Click(ui,ready?"完成":"稍后配置");
        }
    }
    static void Remove(string origin,bool keep){
        Must(Path.GetDirectoryName(Target)==Sandbox&&Path.GetFileName(Target).StartsWith("试装 "),"isolated removal");
        string marker=Path.Combine(Target,"用户测试文件.txt");
        if(keep){using(var s=new StreamWriter(File.Open(marker,FileMode.CreateNew)))s.Write("SENTINEL");}
        using(var k=Registry.CurrentUser.OpenSubKey(TestKey))Must(k!=null&&(string)k.GetValue("InstallLocation")==Target,"registered test folder only");
        using(var ui=Get(origin,"Remove")){
            Await(ui,"卸载 LatticeMC Studio");Click(ui,"确认卸载");
            Await(ui,"已卸载 LatticeMC Studio");Photo(ui,"removed");
            Must(Registry.CurrentUser.OpenSubKey(TestKey)==null,"registration gone");
            Must(!File.Exists(Path.Combine(Desk,"LatticeMC Studio 0.15 RC3.lnk"))&&Directory.GetFiles(Menu,"*.lnk",SearchOption.AllDirectories).Length==0,"shortcuts gone");
            Must(keep?(File.ReadAllText(marker)=="SENTINEL"&&Directory.GetFiles(Target).Length==1):!Directory.Exists(Target),"clean directory or preserve extra");
            Click(ui,"完成");
        }
    }
    [STAThread] static int Main(string[] args){
        Console.OutputEncoding=System.Text.Encoding.UTF8;
        Application.EnableVisualStyles();Application.SetCompatibleTextRenderingDefault(false);
        Application.SetUnhandledExceptionMode(UnhandledExceptionMode.ThrowException);
        try{
            Mode=args[0];string id=args[1];
            if(!System.Text.RegularExpressions.Regex.IsMatch(id,"^[0-9]{2}$"))throw new ArgumentException();
            Target=Path.Combine(Sandbox,"试装 "+id);Desk=Path.Combine(Sandbox,"Windows 桌面 "+id);Menu=Path.Combine(Sandbox,"开始菜单 "+id);
            int result=1;
            using(var loop=new ApplicationContext())using(var entry=new Control()){
                var h=entry.Handle;
                entry.BeginInvoke((Action)delegate{
                try{
                Must(SynchronizationContext.Current is WindowsFormsSynchronizationContext,"real STA event loop");
                if(Mode=="full"||Mode=="offline"){
                    string setup=Path.GetFullPath(args[2]);
                    Must(Path.GetDirectoryName(setup)==TestScope.Dist && setup.EndsWith("-Setup.exe"),"distribution only");
                    Install(setup,Mode=="full");
                }
                else if(Mode=="manage")Manage();
                else if(Mode=="remove"||Mode=="keep")Remove(Path.Combine(Sandbox,"helper-"+id+".exe"),Mode=="keep");
                else throw new ArgumentException();
                Console.WriteLine("PASS "+checks+" assertions");result=0;
                }catch(Exception e){Console.Error.WriteLine(e.GetType().Name+" "+e.Message+" "+e.StackTrace);}
                finally{loop.ExitThread();}
                });
                Application.Run(loop);
            }
            return result;
        }catch(Exception e){Console.Error.WriteLine(e);return 1;}
    }
}
