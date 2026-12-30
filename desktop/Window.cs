using System;
using System.Drawing;
using System.Diagnostics;
using System.Windows.Forms;
using System.Threading.Tasks;
using System.Runtime.InteropServices;
using Microsoft.Web.WebView2.Core;
using Microsoft.Web.WebView2.WinForms;

internal sealed class StudioWindow:Form {
    readonly DesktopSession app;
    internal readonly bool Primary;
    readonly Panel splash;
    readonly Label status;
    readonly PictureBox emblem;
    internal readonly WebView2 View;
    internal CoreWebView2 Browser {get{return View.CoreWebView2;}}
    internal bool Loaded,ClosingNow;
    internal string StartAddress;
    bool fullscreen;
    Rectangle bounds;
    FormWindowState oldState;
    [DllImport("dwmapi.dll")] static extern int DwmSetWindowAttribute(IntPtr h,int key,ref int value,int len);
    const int LibraryAction=0x1D20;
    [DllImport("user32.dll")] static extern IntPtr GetSystemMenu(IntPtr hwnd,bool revert);
    [DllImport("user32.dll",CharSet=CharSet.Unicode)] static extern bool AppendMenu(IntPtr menu,uint flags,UIntPtr command,string text);
    protected override void WndProc(ref Message message){
        if(Primary && message.Msg==0x0112 && (message.WParam.ToInt64()&0xfff0)==LibraryAction){
            if(!ClosingNow && !app.Finishing)BeginInvoke((Action)Starter.LocationDialog);
            return;
        }
        base.WndProc(ref message);
    }
    internal static readonly Color Navy=Color.FromArgb(14,34,49);
    internal StudioWindow(DesktopSession owner,bool main,string title){
        app=owner;Primary=main;Text=title;
        AutoScaleMode=AutoScaleMode.Dpi;AutoScaleDimensions=new SizeF(96,96);
        BackColor=Navy;StartPosition=FormStartPosition.CenterScreen;
        MinimumSize=new Size(850,570);Size=new Size(1280,850);DoubleBuffered=true;
        Icon=Icon.ExtractAssociatedIcon(Application.ExecutablePath);
        WindowState=FormWindowState.Maximized;
        View=new WebView2{Dock=DockStyle.Fill,DefaultBackgroundColor=Navy,AllowExternalDrop=false};
        Controls.Add(View);
        splash=new Panel{BackColor=Navy,Size=new Size(540,186)};
        emblem=new PictureBox{Image=new Icon(Icon,128,128).ToBitmap(),Bounds=new Rectangle(229,0,82,82),SizeMode=PictureBoxSizeMode.Zoom};
        splash.Controls.Add(emblem);
        splash.Controls.Add(new Label{Text="LatticeMC Studio",ForeColor=Color.White,Font=new Font("Segoe UI",21,FontStyle.Bold),Bounds=new Rectangle(0,84,540,49),TextAlign=ContentAlignment.MiddleCenter});
        status=new Label{Text=main?"正在核对程序文件…":"正在打开页面…",ForeColor=Color.FromArgb(156,214,212),Font=new Font("Microsoft YaHei UI",10),
            Bounds=new Rectangle(0,139,540,27),TextAlign=ContentAlignment.MiddleCenter};
        splash.Controls.Add(status);Controls.Add(splash);splash.BringToFront();
        Resize+=(s,e)=>CenterSplash();Shown+=(s,e)=>CenterSplash();
        FormClosing+=(s,e)=>{
            if(ClosingNow || app.Finishing)return;
            if(Primary){e.Cancel=true;app.CloseRequested();}
            else if(app.HasTransfer(this)){e.Cancel=true;app.Tell(this,"当前窗口有文件正在导出，请在保存结束后关闭。");}
        };
        FormClosed+=(s,e)=>{app.Forget(this);};
        KeyPreview=true;
#if PROBE
        Opacity=0;ShowInTaskbar=false;WindowState=FormWindowState.Normal;StartPosition=FormStartPosition.Manual;Location=new Point(-15000,-15000);ClientSize=new Size(1540,942);
#endif
    }
    void CenterSplash(){splash.Left=(ClientSize.Width-splash.Width)/2;splash.Top=(ClientSize.Height-splash.Height)/2;}
    internal void Status(string text){if(!IsDisposed)status.Text=text;}
    protected override void OnHandleCreated(EventArgs e){
        base.OnHandleCreated(e);
        if(Primary){
            var menu=GetSystemMenu(Handle,false);
            if(menu!=IntPtr.Zero){
                AppendMenu(menu,0x0800,UIntPtr.Zero,null);
                AppendMenu(menu,0,new UIntPtr(LibraryAction),"工作台资料目录…");
            }
        }
        try{
            int dark=1, color=Navy.R|(Navy.G<<8)|(Navy.B<<16),white=0xFFFFFF;
            DwmSetWindowAttribute(Handle,20,ref dark,4);DwmSetWindowAttribute(Handle,35,ref color,4);DwmSetWindowAttribute(Handle,36,ref white,4);
        }catch{}
    }
    internal void Front(){
        if(IsDisposed)return;
        if(WindowState==FormWindowState.Minimized)WindowState=FormWindowState.Maximized;
        Show();BringToFront();Activate();if(Loaded)View.Focus();
    }
    internal void Full(bool enter){
        if(enter==fullscreen||IsDisposed)return;
        fullscreen=enter;
        if(enter){
            oldState=WindowState;bounds=oldState==FormWindowState.Normal?Bounds:RestoreBounds;
            var screen=Screen.FromControl(this);
            WindowState=FormWindowState.Normal;FormBorderStyle=FormBorderStyle.None;Bounds=screen.Bounds;
        }else{
            FormBorderStyle=FormBorderStyle.Sizable;Bounds=bounds;WindowState=oldState;
        }
    }
    internal async Task Attach(CoreWebView2Environment env){
        var opts=env.CreateCoreWebView2ControllerOptions();
        opts.ProfileName="LatticeMC";opts.IsInPrivateModeEnabled=true;
        await View.EnsureCoreWebView2Async(env,opts);
        if(IsDisposed||app.Finishing)return;
        var web=Browser;
        var cfg=web.Settings;
        cfg.IsStatusBarEnabled=false;cfg.AreDefaultContextMenusEnabled=false;
        cfg.AreDevToolsEnabled=false;cfg.AreHostObjectsAllowed=false;cfg.IsWebMessageEnabled=false;
        cfg.IsPasswordAutosaveEnabled=false;cfg.IsGeneralAutofillEnabled=false;
        cfg.IsBuiltInErrorPageEnabled=false;cfg.IsSwipeNavigationEnabled=false;
        cfg.IsScriptEnabled=true;cfg.AreDefaultScriptDialogsEnabled=true;
        web.PermissionRequested+=(s,e)=>{
            // Batch export still requires an individual Windows Save As dialog for each file.
            bool own=app.Local(web.Source) && (app.Local(e.Uri)||e.Uri==app.Origin ||e.Uri==app.Origin+"/");
            bool export=own && e.PermissionKind==CoreWebView2PermissionKind.MultipleAutomaticDownloads;
            e.SavesInProfile=false;
            e.State=export?CoreWebView2PermissionState.Allow:CoreWebView2PermissionState.Deny;
#if PROBE
            Console.WriteLine("permission "+e.PermissionKind+" same="+own+" allowed="+export);
#endif
        };
        web.LaunchingExternalUriScheme+=(s,e)=>{e.Cancel=true;};
        web.FrameNavigationStarting+=(s,e)=>{e.Cancel=true;};
        web.NavigationStarting+=(s,e)=>{
            if(!app.Local(e.Uri)){e.Cancel=true;return;}
            if(!Primary&&app.HomeLink(e.Uri)){
                string dest=e.Uri;e.Cancel=true;BeginInvoke((Action)(()=>app.FocusHome(this,dest)));return;
            }
        };
        web.NewWindowRequested+=(s,e)=>{
            e.Handled=true;string link=e.Uri;
            if(!app.Finishing && app.Local(link))BeginInvoke((Action)(()=>app.Popup(link)));
        };
        web.AddWebResourceRequestedFilter("http://*",CoreWebView2WebResourceContext.All);
        web.AddWebResourceRequestedFilter("https://*",CoreWebView2WebResourceContext.All);
        web.WebResourceRequested+=(s,e)=>{
            if(!app.Local(e.Request.Uri))
                e.Response=env.CreateWebResourceResponse(null,403,"Outside local workspace","Cache-Control: no-store");
            else if(app.Exporting && e.Request.Uri==app.Address+"api/quit"){
                var note=System.Text.Encoding.UTF8.GetBytes("{\"error\":\"还有文件正在导出，请先完成保存。\"}");
                e.Response=env.CreateWebResourceResponse(new System.IO.MemoryStream(note,false),400,"Download pending",
                    "Content-Type: application/json; charset=utf-8\r\nCache-Control: no-store");
            }
        };
        web.DownloadStarting+=(s,e)=>app.Download(this,e);
        web.ContainsFullScreenElementChanged+=(s,e)=>Full(web.ContainsFullScreenElement);
        web.WindowCloseRequested+=(s,e)=>{if(!app.Finishing)BeginInvoke((Action)Close);};
        web.DocumentTitleChanged+=(s,e)=>{if(!Primary)Text=app.Caption(web.Source);};
        web.ProcessFailed+=(s,e)=>{
            bool entire=e.ProcessFailedKind==CoreWebView2ProcessFailedKind.BrowserProcessExited;
            if(!app.Finishing && !IsDisposed && (e.ProcessFailedKind==CoreWebView2ProcessFailedKind.RenderProcessExited||entire))
                BeginInvoke((Action)(()=>app.ViewFailed(this,entire)));
        };
        web.NavigationCompleted+=(s,e)=>{
            if(IsDisposed||app.Finishing||ClosingNow)return;
            if(!e.IsSuccess){
                if(e.WebErrorStatus!=CoreWebView2WebErrorStatus.OperationCanceled && !Loaded)
                    BeginInvoke((Action)(()=>app.LoadFailed(this)));
                return;
            }
            if(!app.Local(web.Source))return;
            Loaded=true;splash.Hide();View.BringToFront();View.Focus();
        };
        // F11 and Escape use the same fullscreen state as the CT view's own button.
        await web.AddScriptToExecuteOnDocumentCreatedAsync(
            "addEventListener('keydown',e=>{if(e.key!=='F11'||e.repeat)return;e.preventDefault();"+
            "const p=document.fullscreenElement?document.exitFullscreen():document.documentElement.requestFullscreen();if(p)p.catch(()=>{});},true);");
    }
    internal void Navigate(string link){
        if(IsDisposed||app.Finishing||!app.Local(link))return;
        StartAddress=link;View.Source=new Uri(link);
    }
    protected override void Dispose(bool disposing){
        if(disposing && emblem!=null && emblem.Image!=null){var bitmap=emblem.Image;emblem.Image=null;bitmap.Dispose();}
        base.Dispose(disposing);
    }
}
