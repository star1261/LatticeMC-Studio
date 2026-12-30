using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using System.Threading.Tasks;
using System.Windows.Forms;
using System.Text.RegularExpressions;
using Microsoft.Web.WebView2.Core;
using Microsoft.Web.WebView2.WinForms;

internal sealed class DesktopSession:IDisposable{
    internal readonly StudioWindow Main;
    internal readonly List<StudioWindow> Children=new List<StudioWindow>();
    internal readonly EngineHost Host;
    readonly System.Threading.EventWaitHandle activate;
    readonly Timer watch=new Timer{Interval=250};
    readonly string profile;
    readonly Dictionary<StudioWindow,int> saving=new Dictionary<StudioWindow,int>();
    internal CoreWebView2Environment Environment2;
    internal Action Verify;
    internal bool Finishing,Ready,Started;
    bool requesting,recovering;
    internal int Result;
    internal string Address{get{return Host.Url;}}
    internal string Origin{get{return Address==null?"":new Uri(Address).GetLeftPart(UriPartial.Authority);}}
#if PROBE
    internal Func<string,string> TestSave;
    internal readonly List<string> Alerts=new List<string>();
#endif
    internal DesktopSession(EngineHost process,System.Threading.EventWaitHandle signal,string path,bool viewer){
        Host=process;activate=signal;profile=path;
        Main=new StudioWindow(this,true,"LatticeMC Studio   ·   晶格放疗工作台"+(viewer?"   |   浏览模式":"")+"   ·   0.15 RC3 Fix 1");
        Main.Shown+=(s,e)=>OpenDesktop();
        watch.Tick+=(s,e)=>{
            if(activate.WaitOne(0))Main.Front();
            if(Ready && Host.Ended && !Finishing && !requesting && !Exporting)Finish();
        };
    }
    internal void Tell(IWin32Window window,string text){
#if PROBE
        Alerts.Add(text);
#else
        MessageBox.Show(window,text,"LatticeMC Studio",MessageBoxButtons.OK,MessageBoxIcon.Information);
#endif
    }
    internal bool Local(string link){
        if(Address==null||String.IsNullOrEmpty(link)||!link.StartsWith(Address,StringComparison.Ordinal)||
           link.IndexOfAny(new[]{'\\','\r','\n','\t'})>=0)return false;
        Uri u;
        return Uri.TryCreate(link,UriKind.Absolute,out u)&&u.Scheme=="http"&&u.Host=="127.0.0.1"&&
            u.UserInfo=="" && u.AbsoluteUri.StartsWith(Address,StringComparison.Ordinal);
    }
    internal bool HomeLink(string link){return Local(link) && (link==Address||link.StartsWith(Address+"#",StringComparison.Ordinal));}
    internal string Caption(string link){
        string label="研究视图";
        if(Local(link)){
            string name=new Uri(link).AbsolutePath;
            if(name.EndsWith("review.html"))label="剂量对比";
            else if(name.EndsWith("experiments.html"))label="批量实验";
            else if(name.EndsWith("ct-view.html"))label="CT 三视图";
            else if(name.EndsWith("report.html"))label="剂量报告";
            else if(name.EndsWith("analysis.html"))label="晶格分析";
            else if(name.EndsWith("compare.html"))label="重复计算对照";
            else if(name.Contains("/results/"))label="研究报告";
        }
        return label+"   ·   LatticeMC Studio";
    }
    async void OpenDesktop(){
        watch.Start();
        try{
            await Task.Run(Verify);
            Main.Status("正在准备独立窗口…");
            var options=new CoreWebView2EnvironmentOptions();
            options.Language="zh-CN";
            Environment2=await CoreWebView2Environment.CreateAsync(null,profile,options);
            await Main.Attach(Environment2);
            Main.Status("正在打开本机工作台…");
            Host.Start(true);Started=true;
            await Host.Ready();
            Starter.RememberData();
            if(Host.ModeConflict){
                Main.Text="LatticeMC Studio   ·   晶格放疗工作台"+(Host.ExistingViewer?"   |   浏览模式":"")+"   ·   0.15 RC3 Fix 1";
                Tell(Main,"已接回原后台，计算环境与显卡仍沿用先前设置。更换配置前请保存任务并正常退出。");
            }
            Ready=true;Main.Navigate(Address);
        }catch(Exception ex){
            Result=1;
            string detail=(ex is InvalidOperationException&&Regex.IsMatch(ex.Message,@"[\u4e00-\u9fff]")&&!ex.Message.Contains("http"))?ex.Message:
                "桌面窗口未能启动。请检查 WebView2 运行时和本机资料目录。\n"+ex.GetType().Name+"  "+ex.HResult.ToString("X");
            if(Started&&!Host.Ended&&EngineHost.Valid(Host.Url)&&!Host.Recovered)Host.AskExit();
            Tell(Main,detail);Finish();
        }
    }
    internal async void FocusHome(StudioWindow source,string link){
        if(!HomeLink(link)||Finishing)return;
        Main.Front();
        try{
            var web=Main.Browser;
            if(link!=Address&&web!=null){
                if(web.Source!=link)web.Navigate(link);
                else if(link==Address+"#history"||link==Address+"#cases"){
                    // A repeated link leaves the fragment unchanged. Reuse the page's
                    // existing dialog guards without reloading the workbench or its draft.
                    await web.ExecuteScriptAsync("if(location.hash==='#history'||location.hash==='#cases')window.dispatchEvent(new HashChangeEvent('hashchange'))");
                }
            }
        }catch{
            if(!Finishing&&!Main.IsDisposed)Tell(Main,"未能打开工作台页面，请稍后再试。");
            return;
        }
        if(!Finishing&&!source.IsDisposed&&!source.Primary&&!HasTransfer(source))source.Close();
    }
    internal async void Popup(string link){
        if(Finishing||!Local(link))return;
        if(HomeLink(link)){FocusHome(Main,link);return;}
        var open=Children.FirstOrDefault(x=>!x.IsDisposed&&(x.Loaded?x.Browser.Source==link:x.StartAddress==link));
        if(open!=null){open.Front();return;}
        var f=new StudioWindow(this,false,Caption(link)){StartAddress=link};Children.Add(f);
        try{
            f.Show();
            await f.Attach(Environment2);
            if(!f.IsDisposed&&!Finishing)f.Navigate(link);
        }catch{
            if(!f.IsDisposed&&!Finishing){
                f.Close();Tell(Main,"未能打开研究窗口，主工作台保持运行。请稍后再试。");
            }
        }
    }
    internal void Forget(StudioWindow f){Children.Remove(f);saving.Remove(f);}
    internal bool Exporting{get{return saving.Count!=0;}}
    internal bool HasTransfer(StudioWindow f){return saving.ContainsKey(f)&&saving[f]>0;}
    void EndTransfer(StudioWindow f){
        if(HasTransfer(f)&&--saving[f]<=0)saving.Remove(f);
    }
    bool DownloadAllowed(StudioWindow f,string url){
        if(!Local(f.Browser.Source)||url==null)return false;
        return Local(url)||url.StartsWith("blob:"+Origin+"/",StringComparison.Ordinal)||
            url.StartsWith("data:image/png",StringComparison.OrdinalIgnoreCase)||
            url.StartsWith("data:text/csv",StringComparison.OrdinalIgnoreCase);
    }
    string Choose(StudioWindow f,string name){
#if PROBE
        return TestSave(name);
#else
        using(var dialog=new SaveFileDialog{FileName=name,Title="导出到本机",OverwritePrompt=true,CheckPathExists=true,RestoreDirectory=true,AddExtension=true,DefaultExt=Path.GetExtension(name).TrimStart('.')}){
            return dialog.ShowDialog(f)==DialogResult.OK?dialog.FileName:"";
        }
#endif
    }
    internal void Download(StudioWindow f,CoreWebView2DownloadStartingEventArgs e){
        e.Handled=true;
        var op=e.DownloadOperation;
        if(Finishing||requesting||!DownloadAllowed(f,op.Uri)){e.Cancel=true;return;}
        var def=e.GetDeferral();
        saving[f]=HasTransfer(f)?saving[f]+1:1;
        f.BeginInvoke((Action)(()=>{
            bool tracking=false;
            try{
                var name=Path.GetFileName(e.ResultFilePath);
                if(String.IsNullOrWhiteSpace(name)||name.Length>180||name.IndexOfAny(Path.GetInvalidFileNameChars())>=0)name="LatticeMC-export.dat";
                string path=Choose(f,name);
                if(String.IsNullOrEmpty(path)||f.IsDisposed||Finishing){e.Cancel=true;return;}
                e.ResultFilePath=Path.GetFullPath(path);
                EventHandler<object> change=null;
                change=(sender,args)=>{
                    if(op.State==CoreWebView2DownloadState.InProgress)return;
                    op.StateChanged-=change;EndTransfer(f);
                    if(op.State==CoreWebView2DownloadState.Interrupted&&!Finishing&&!f.IsDisposed)
                        f.BeginInvoke((Action)(()=>Tell(f,"文件导出未完成，请检查保存位置和剩余空间。")));
                };
                op.StateChanged+=change;tracking=true;
            }catch{e.Cancel=true;if(!Finishing)Tell(f,"无法保存文件，请选择可写入的位置。");}
            finally{if(!tracking)EndTransfer(f);def.Complete();}
        }));
    }
    internal void LoadFailed(StudioWindow f){
        if(Finishing||f.IsDisposed||Host.Ended)return;
#if PROBE
        Alerts.Add("WebView2 failed to load the local workspace");
        Result=1;
        Finish();
#else
        if(MessageBox.Show(f,"页面暂未载入。是否重新打开？","LatticeMC Studio",MessageBoxButtons.RetryCancel,MessageBoxIcon.Information)==DialogResult.Retry)
            f.Browser.Navigate(f.StartAddress);
        else f.Close();
#endif
    }
    internal void ViewFailed(StudioWindow f,bool entire){
        if(recovering||Finishing||f.IsDisposed)return;
        if(!entire){
            try{f.Browser.Reload();return;}catch{}
        }
        recovering=true;
        Tell(Main,"WebView2 窗口意外关闭。计算服务仍在运行，重新打开本版本可恢复连接。");
        Result=2;Finish();
    }
    internal async void CloseRequested(){
        if(requesting||Finishing)return;
        if(!Ready){Tell(Main,"正在初始化，请稍后再关闭。");return;}
        if(Exporting){Tell(Main,"还有文件正在导出，请先完成保存。");return;}
        requesting=true;
        try{
#if !PROBE
            bool editing=false;
            try{if(Main.Loaded)editing=await Main.Browser.ExecuteScriptAsync("!!document.querySelector('#planDialog[open]')")=="true";}catch{editing=true;}
            if(Children.Count>0||editing){
                string note=editing?"晶格方案仍在编辑中，退出会丢失未保存的修改。":"退出将同时关闭 "+Children.Count+" 个研究窗口。";
                if(MessageBox.Show(Main,note+"\n已保存需要的内容，确认退出吗？","退出 LatticeMC Studio",
                    MessageBoxButtons.OKCancel,MessageBoxIcon.Question,MessageBoxDefaultButton.Button2)!=DialogResult.OK)return;
            }
#endif
            var result=await Task.Run(()=>Host.AskExit());
            if(result==EngineHost.Shutdown.Done){Finish();return;}
            if(result==EngineHost.Shutdown.InUse)Tell(Main,"正在计算、导入或执行批量任务，工作台已保持打开。请先完成任务，或在工作台中暂停或取消。");
            else Tell(Main,"服务暂未确认退出，当前窗口已保留。请稍后重试。");
        }finally{requesting=false;}
    }
    void Finish(){
        if(Finishing)return;
        Finishing=true;watch.Stop();
        foreach(var child in Children.ToArray()){child.ClosingNow=true;child.Close();}
        Main.ClosingNow=true;Main.Close();
    }
    public void Dispose(){
        watch.Dispose();foreach(var f in Children.ToArray())f.Dispose();if(!Main.IsDisposed)Main.Dispose();
    }
}
