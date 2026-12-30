using System;
using System.Drawing;
using System.Drawing.Drawing2D;
using System.IO;
using System.Threading;
using System.Threading.Tasks;
using System.Windows.Forms;
using System.Linq;

internal enum Page { Install, Attach, Manage, Remove, Repair }
internal sealed class Wizard: Form {
    static readonly Color Ink=Color.FromArgb(18,43,60),Muted=Color.FromArgb(71,97,115),
        Teal=Color.FromArgb(0,111,103),Border=Color.FromArgb(202,216,223),
        Wash=Color.FromArgb(241,247,249),Amber=Color.FromArgb(149,81,12);
    readonly Installation install;
    readonly Page page;
    readonly float zoom;
    readonly Panel body,foot;
    readonly Compute machine;
    internal string root,RepairFrom;
    string choice="auto";
    bool busy=false,canStop=false;
    CancellationTokenSource cts;
    string linkProblem="",linuxLocation="";
    Label progressText,percent;
    Panel bar;
    internal int Px(double n){return (int)Math.Round(n*zoom);}
    Rectangle Rect(int x,int y,int w,int h){return new Rectangle(Px(x),Px(y),Px(w),Px(h));}
    Font TypeFace(float n,bool bold){return new Font("Microsoft YaHei UI",n*zoom,bold?FontStyle.Bold:FontStyle.Regular,GraphicsUnit.Pixel);}
    internal Wizard(Installation scope,string folder,Page start,float scale=0,Compute computer=null){
        install=scope;root=folder;page=start;machine=computer??new Compute();
        if(start==Page.Repair)choice=scope.Selection(scope.Location());
        using(var g=Graphics.FromHwnd(IntPtr.Zero))
            zoom=scale>0?scale:Math.Max(0.8f,Math.Min(g.DpiX/96f,Math.Min((Screen.PrimaryScreen.WorkingArea.Height-60f)/480f,(Screen.PrimaryScreen.WorkingArea.Width-20f)/680f)));
        AutoScaleMode=AutoScaleMode.None;BackColor=Color.White;DoubleBuffered=true;
        ClientSize=new Size(Px(680),Px(480));
        Text=(start==Page.Remove?"卸载":start==Page.Manage?"计算环境":"安装")+" · "+Installation.Product;
        FormBorderStyle=FormBorderStyle.FixedSingle;MaximizeBox=false;StartPosition=FormStartPosition.CenterScreen;
        Font=TypeFace(14,false);Icon=Icon.ExtractAssociatedIcon(Files.Self);
        var top=Area(this,0,0,680,76,Ink);
        top.Controls.Add(new PictureBox{Bounds=Rect(27,16,44,44),Image=new Icon(Icon,64,64).ToBitmap(),SizeMode=PictureBoxSizeMode.Zoom});
        Txt(top,"LatticeMC Studio",85,10,400,33,22,Color.White,true);
        Txt(top,"晶格放疗科研工作台",86,42,340,23,13,Color.FromArgb(171,211,216));
        Txt(top,"0.15.0  RC3     /     Windows x64",374,22,278,32,14,Color.FromArgb(212,231,235),false,ContentAlignment.MiddleRight);
        Area(this,0,76,680,3,Color.FromArgb(25,181,165));
        body=Area(this,0,79,680,329,Color.White);
        Area(this,0,408,680,1,Border);
        foot=Area(this,0,409,680,71,Color.FromArgb(247,249,251));
        FormClosing+=(s,e)=>{if(!busy)return;e.Cancel=true;if(canStop)Stop();};
        if(start==Page.Install||start==Page.Attach||start==Page.Repair)Options();
        else if(start==Page.Remove)RemovePage();
        else Shown+=(s,e)=>{
            choice=install.Selection(root);
            ShowChoice();
        };
    }
    Panel Area(Control parent,int x,int y,int w,int h,Color bg){
        var area=new Panel{Bounds=Rect(x,y,w,h),BackColor=bg};
        parent.Controls.Add(area);return area;
    }
    Label Txt(Control parent,string text,int x,int y,int w,int h,int size,Color fg,bool bold=false,ContentAlignment align=ContentAlignment.MiddleLeft){
        var t=new Label{Text=text,ForeColor=fg,Font=TypeFace(size,bold),Bounds=Rect(x,y,w,h),
            TextAlign=align,UseMnemonic=false,AutoEllipsis=true,BackColor=Color.Transparent};
        parent.Controls.Add(t);return t;
    }
    Button ButtonAt(Control area,string text,int x,int y,int w,int h,Action click,int kind=0){
        var b=new Button{Text=text,Bounds=Rect(x,y,w,h),UseVisualStyleBackColor=false,
            Font=TypeFace(14,kind==1),FlatStyle=FlatStyle.Flat,Cursor=Cursors.Hand,
            BackColor=kind==1?Teal:kind==2?area.BackColor:Color.White,
            ForeColor=kind==1?Color.White:kind==2?Teal:Ink,TabStop=true,UseMnemonic=false};
        b.FlatAppearance.BorderSize=kind==0?1:0;b.FlatAppearance.BorderColor=Border;
        b.FlatAppearance.MouseOverBackColor=kind==1?Color.FromArgb(0,87,81):Color.FromArgb(225,241,240);
        b.Click+=(s,e)=>{try{click();}catch(Exception ex){Warn(Program.Advice(ex));}};
        area.Controls.Add(b);return b;
    }
    Button Primary(string text,Action click){
        var b=ButtonAt(foot,text,500,16,150,39,click,1);AcceptButton=b;return b;
    }
    void Secondary(string text,Action click){ButtonAt(foot,text,370,16,117,39,click);}
    void Warn(string msg){MessageBox.Show(this,msg,Text,MessageBoxButtons.OK,MessageBoxIcon.Information);}
    bool Ask(string msg,string title){return MessageBox.Show(this,msg,title,MessageBoxButtons.OKCancel,MessageBoxIcon.Information,MessageBoxDefaultButton.Button2)==DialogResult.OK;}
    void Header(string headline,string sub){
        Txt(body,headline,30,17,620,39,23,Ink,true);
        Txt(body,sub,31,56,618,31,14,Muted);
    }
    void Guide(){install.Guide(root);}
    void GuideButton(){ButtonAt(foot,"安装说明",17,17,91,37,Guide,2);}
    void Clear(){
        busy=false;canStop=false;AcceptButton=null;CancelButton=null;
        foreach(var panel in new[]{body,foot}){
            panel.SuspendLayout();
            while(panel.Controls.Count>0)panel.Controls[0].Dispose();
            panel.ResumeLayout();
        }
    }
    CheckBox Choice(string text,int y,bool initial){
        var w=new CheckBox{Bounds=Rect(31,y,600,30),Checked=initial,ForeColor=Ink,Text=text,Font=TypeFace(15,false),Cursor=Cursors.Hand,UseMnemonic=false};
        body.Controls.Add(w);return w;
    }
    internal void Options(){
        Clear();bool attach=page==Page.Attach,repair=page==Page.Repair;
        if(repair)Header("重新安装 LatticeMC Studio","原安装目录或安装助手已缺失。请在新目录安装，成功后更新本版入口。");
        else Header(attach?"添加工作台入口":"安装 LatticeMC Studio",attach?"程序已解压。确认后会添加开始菜单和 Windows 卸载入口。":"独立桌面工作台、计算引擎和公开物理资源，建议预留 2.2 GB。");
        Txt(body,"安装位置",31,99,360,25,14,Ink,true);
        var frame=Area(body,31,132,510,38,Border);
        var inner=Area(frame,1,1,508,36,Color.White);
        var path=new TextBox{Bounds=Rect(10,7,489,26),Font=TypeFace(15,false),BorderStyle=BorderStyle.None,BackColor=Color.White,ForeColor=Ink,
            Text=root,MaxLength=110,ReadOnly=attach,AutoSize=false};
        inner.Controls.Add(path);
        var browse=ButtonAt(body,"更改位置",551,132,98,38,()=>{
            using(var dlg=new FolderBrowserDialog{Description="选择上级目录。安装助手将在该处新建 "+Installation.PathLeaf+"。",ShowNewFolderButton=true}){
                if(dlg.ShowDialog(this)==DialogResult.OK)path.Text=Path.Combine(dlg.SelectedPath,Installation.PathLeaf);
            }
        });
        browse.Enabled=!attach;
        Txt(body,repair?"保留原目录和资料。取消时不修改已有安装记录。":attach?"登记后请从 Windows「已安装的应用」卸载，勿直接删除程序目录。":"将创建新目录。已有病例、结果和其他版本会保留。",31,175,618,24,13,Muted);
        var desktop=Choice("创建桌面快捷方式",211,true);
        var compute=Choice("安装后检查计算环境",247,choice!="");
        Txt(body,"浏览 CT 和准备布球可以跳过这一步。安装系统组件会另行征得确认。",50,279,605,29,13,Muted);
        Txt(foot,"仅供科研",31,18,180,34,13,Muted);
        Secondary("取消",Close);
        ActiveControl=Primary(repair?"确认重装":attach?"添加入口":"开始安装",()=>{
            root=Files.Target(path.Text.Trim(),!attach);
            if(repair)install.CheckRepair(RepairFrom,root);
            Deploy(desktop.Checked,compute.Checked,attach);
        });
    }
    internal void ProgressView(string title,string intro,bool cancelable){
        Clear();busy=true;canStop=cancelable;
        Header(title,intro);
        var bg=Area(body,30,111,620,130,Wash);
        progressText=Txt(bg,"准备中…",22,14,486,39,16,Ink,true);
        percent=Txt(bg,"",508,14,89,39,17,Teal,true,ContentAlignment.MiddleRight);
        var rail=Area(bg,23,65,574,7,Color.FromArgb(206,222,227));
        bar=Area(rail,0,0,0,7,Teal);
        Txt(bg,cancelable?"核对文件　　　　安装工作台与物理资源　　　　启动自检":"此窗口会在操作完成后更新。",22,79,580,38,13,Muted);
        if(cancelable)ButtonAt(foot,"取消安装",531,16,119,39,Stop);
        else Txt(foot,"请稍候",30,17,400,34,14,Muted);
    }
    void Stop(){
        if(cts!=null && canStop && !cts.IsCancellationRequested){
            cts.Cancel();canStop=false;
            progressText.Text="正在撤销本次安装…";foreach(Control c in foot.Controls)c.Enabled=false;
        }
    }
    internal void Step(int n,string text){
        if(InvokeRequired){Invoke((Action)(()=>Step(n,text)));return;}
        if(!busy || progressText.IsDisposed)return;
        if(n>=99)canStop=false;
        progressText.Text=text;percent.Text=n<0?"":n.ToString()+"%";
        bar.Width=n<0?0:Px(574*n/100.0);
        if(n<0){
            bar.Parent.Visible=false;
            if(!progressText.Parent.Controls.OfType<ProgressBar>().Any())
                progressText.Parent.Controls.Add(new ProgressBar{Bounds=Rect(23,61,574,10),Style=ProgressBarStyle.Marquee,MarqueeAnimationSpeed=24});
        }
        if(n>=99)foreach(Control c in foot.Controls)c.Enabled=false;
    }
    async void Deploy(bool desktop,bool check,bool attach){
        bool placed=attach;
        try{
            cts=new CancellationTokenSource();
            ProgressView(attach?"正在添加入口":"正在安装工作台","操作只涉及这个版本的文件和当前用户的启动入口。",!attach);
            if(!attach){
                var pack=new Package(Files.Self,Step,cts.Token);
                await Task.Run(()=>pack.Extract(root));
                placed=true;
            }
            Step(100,"正在登记当前用户的快捷方式和卸载入口");
            // Reserve Windows shell integration for the STA thread.
            linkProblem=install.Register(root,desktop,!check,RepairFrom);
            choice=install.Selection(root);
            if(linkProblem!="")Warn(linkProblem);
            if(!await Task.Run(()=>Installation.HasRuntime(root)))
                Warn("未检测到可用的 Microsoft Edge WebView2 运行时。\n点击「打开工作台」时可选择启动微软安装程序。离线电脑请先由管理员安装 Evergreen 运行时。");
            ShowChoice();
        }catch(Exception ex){
            busy=false;
            if(!placed){
                if(!(ex is OperationCanceledException))Warn(Program.Advice(ex));
                Options();
            }else Failure("工作台文件已安装",Program.Advice(ex)+(page==Page.Repair?"\n原文件仍保留，请重新打开安装程序核对入口。":"\n可从安装目录打开「安装助手.exe」，重新添加入口。"));
        }finally{if(cts!=null){cts.Dispose();cts=null;}}
    }
    internal void Failure(string title,string detail){
        Clear();Header(title,"已保留资料与现有安装。");
        Txt(body,detail,31,100,620,160,15,Ink);
        Primary("关闭",Close);
    }
    void Open(bool viewer){
        install.Launch(root,viewer);Close();
    }
    void ShowChoice(){
        if(choice=="")BrowsePage();else Detect();
    }
    void SelectChoice(string selected){
        install.SetChoice(root,selected);
        choice=selected;
        ShowChoice();
    }
    void SettingsButtons(){
        GuideButton();
        ButtonAt(foot,"切换环境",108,17,98,37,ModePage,2);
        if(page==Page.Manage)ButtonAt(foot,"恢复快捷方式",207,17,137,37,()=>{
            string result=install.Register(root,true,choice=="");
            Warn(result==""?"桌面和开始菜单入口已就绪。":result);
        },2);
    }
    internal void ModePage(){
        Clear();
        Header("选择启动方式","桌面快捷方式和安装目录中的主程序将沿用同一选择。");
        Txt(body,"计算环境",31,99,618,25,14,Ink,true);
        var values=new[]{"","auto"}.Concat(Compute.Candidates).ToArray();
        var modes=new ComboBox{Bounds=Rect(31,132,615,36),DropDownStyle=ComboBoxStyle.DropDownList,
            Font=TypeFace(15,false),ForeColor=Ink};
        modes.Items.AddRange(new[]{"只浏览影像（不启动 WSL）","自动选择可用的 Ubuntu"}.Concat(Compute.Candidates).ToArray());
        modes.SelectedIndex=Math.Max(0,Array.FindIndex(values,v=>Files.CI.Equals(v,choice)));
        body.Controls.Add(modes);
        Txt(body,"自动模式会跳过版本或依赖不匹配的系统。\n指定发行版时只检查这一项，无法使用时仍可浏览影像。",31,182,612,62,14,Muted);
        Txt(body,"新选择在下次启动工作台时生效。请先保存方案并退出当前工作台。",31,260,612,32,14,Muted);
        Secondary("返回",ShowChoice);
        Primary("保存选择",()=>SelectChoice(values[modes.SelectedIndex]));
    }
    internal void BrowsePage(){
        Clear();Header("工作台已安装","可以离线导入 CT、查看结构和准备晶格布点。");
        var card=Area(body,30,105,620,115,Wash);
        Txt(card,"计算环境可稍后配置",22,13,573,35,17,Teal,true);
        Txt(card,"需要运行模拟时，在开始菜单中选择「配置计算环境」。\n切换前请保存方案并关闭当前工作台。",22,50,578,55,14,Muted);
        ButtonAt(body,"自动检查计算环境",30,245,190,36,()=>SelectChoice("auto"));
        SettingsButtons();Secondary("完成",Close);Primary("打开工作台",()=>Open(true));
    }
    internal async void Detect(){
        try{
            ProgressView("检查计算环境","检查 WSL 版本、Ubuntu 和所需运行库。不会改动系统组件。",false);
            Step(-1,"正在检查本机计算依赖");
            var state=await Task.Run(()=>machine.Inspect(choice));
            if(state.State==Situation.NeedUbuntu)linuxLocation=await Task.Run(()=>machine.Location());
            Outcome(state);
        }catch(Exception ex){Outcome(new Finding(Situation.Failed,"","检查未完成",Program.Advice(ex),"重新检查"));}
    }
    internal void Outcome(Finding f){
        Clear();bool ready=f.State==Situation.Ready;
        Header(ready?(page==Page.Manage?"工作台可启动":"工作台已安装"):"工作台已安装，计算环境待配置",
            ready?"从桌面或开始菜单可再次启动工作台。":"可继续配置计算，或先浏览 CT 和准备布球。");
        var card=Area(body,30,99,620,125,ready?Color.FromArgb(235,247,244):Wash);
        Area(card,0,0,4,125,ready?Teal:Amber);
        Txt(card,f.Headline,22,12,578,40,17,ready?Teal:Amber,true);
        Txt(card,f.Detail,22,53,577,58,14,Ink);
        if(ready){
            Txt(body,"首次启动会准备计算缓存，请为 WSL 所在磁盘预留至少 6 GB。",31,239,619,32,14,Muted);
            Txt(body,"如果浏览版还开着，请先保存方案并关闭当前工作台。",31,273,619,28,13,Muted);
            SettingsButtons();
            Secondary("完成",Close);Primary("打开工作台",()=>Open(false));
        }else{
            if(f.State!=Situation.Failed)ButtonAt(body,"重新检查",30,246,115,37,Detect);
            ButtonAt(body,"先浏览影像",f.State==Situation.Failed?30:158,246,133,37,()=>{
                install.SetChoice(root,"");Open(true);
            });
            SettingsButtons();Secondary("稍后配置",()=>{install.SetChoice(root,"");Close();});Primary(f.Button,()=>Act(f));
        }
    }
    async void Act(Finding f){
        try{
            if(f.State==Situation.Failed){Detect();return;}
            if(f.State==Situation.MissingTool || f.State==Situation.Incompatible){Guide();return;}
            if(f.State==Situation.NeedPackages){
                if(!Ask("将在 "+f.Distribution+" 中以 Linux 管理员身份刷新软件源，并补装缺少的组件。\n\n"+f.Missing+"\n\n需要联网。不会执行系统整体升级，也不会移除软件包。","安装 Ubuntu 运行库"))return;
                ProgressView("正在准备计算环境","使用 Ubuntu 已配置的软件源。请等待安装结束。",false);
                Step(-1,"正在复核目标系统");
                var result=await Task.Run(()=>machine.Packages(f,s=>Step(-1,s),choice));
                Outcome(result);return;
            }
            if(f.State==Situation.NeedWsl&&!Ask("Windows 将联网安装或启用 WSL 组件，可能需要管理员权限和重启。\n\n安装助手不会重启电脑。请等待系统操作结束，再重新检查。","启用 WSL 2"))return;
            if(f.State==Situation.NeedUbuntu&&!Ask("将从系统渠道联网安装 Ubuntu 24.04，保留其他发行版。\n\n安装位置  "+(linuxLocation==""?"Windows 默认位置":linuxLocation)+"\n\n请根据 Ubuntu 提示设置首次登录账户，完成后回到这里。","安装 Ubuntu 24.04"))return;
            Compute.Interactive(f,linuxLocation);
            AwaitSystem(f.State==Situation.NeedWsl);
        }catch(Exception e){
            Outcome(new Finding(Situation.Failed,"","配置尚未完成",Program.Advice(e),"重新检查"));
        }
    }
    internal void AwaitSystem(bool reboot){
        Clear();Header(reboot?"等待 Windows 启用 WSL":"等待 Ubuntu 初始化","请先完成系统窗口里的操作，然后在这里重新检查。");
        var info=Area(body,30,100,620,134,Wash);
        Txt(info,reboot?"如果 Windows 提示重启":"完成 Ubuntu 用户设置",20,12,580,42,17,Ink,true);
        Txt(info,reboot?"请保存手头的工作并手动重启。重新登录后，从开始菜单中打开「配置计算环境」继续。":"如有提示，请在 Ubuntu 窗口中输入用户名和密码。输入密码时可能看不到字符。进入系统后可以关闭 Ubuntu 窗口。",20,55,575,68,14,Muted);
        GuideButton();Secondary("稍后继续",Close);Primary("重新检查",Detect);
    }
    internal void RemovePage(){
        Clear();Header("卸载 LatticeMC Studio","只移除这个版本的程序文件、快捷方式和安装记录。");
        var area=Area(body,30,99,620,125,Wash);
        Txt(area,"以下内容会保留",22,12,580,40,17,Ink,true);
        Txt(area,"病例、研究结果和用户新增文件\nWSL、Ubuntu、运行库和计算缓存",22,52,574,59,15,Muted);
        Txt(body,root,31,240,620,50,14,Muted);
        Secondary("取消",Close);var b=Primary("确认卸载",RemoveNow);
        AcceptButton=null;b.BackColor=Color.FromArgb(159,58,45);
    }
    async void RemoveNow(){
        try{
            ProgressView("正在卸载工作台","仅移除清单与摘要均匹配的文件。",false);
            int kept=await Task.Run(()=>install.Remove(Files.Self,Step));
            Clear();Header("已卸载 LatticeMC Studio","用户资料和 Ubuntu 环境均已保留。");
            Txt(body,kept==0?"已移除这版程序及其启动入口。":"安装目录中有新增或修改的内容，这些文件已保留。",31,112,620,90,15,Ink);
            Primary("完成",Close);
        }catch(Exception e){Failure("卸载未完成",Program.Advice(e));}
    }
}
