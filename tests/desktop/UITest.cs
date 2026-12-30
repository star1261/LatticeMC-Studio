#if !PROBE
#error Compile this entry point with /define:PROBE to keep the test windows hidden.
#endif
using System;
using System.Text.RegularExpressions;
using System.Web.Script.Serialization;
using System.Linq;
using System.IO;
using System.Text;
using System.Diagnostics;
using System.Collections.Generic;
using System.Threading.Tasks;
using System.Threading;
using System.Windows.Forms;
using Microsoft.Web.WebView2.Core;
internal static class UITest {
    static DesktopSession app;
    static StudioWindow main;
    static string t,m,folder,id,full,ct,log,output;
    static readonly JavaScriptSerializer Json=new JavaScriptSerializer();
    static readonly Stopwatch timer=Stopwatch.StartNew();
    static int status=2;
    static void Line(string msg){
        string line=timer.Elapsed.TotalSeconds.ToString("F2")+" "+msg;
        Console.WriteLine(line);File.AppendAllText(log,line+"\n",new UTF8Encoding(false));
    }
    static void Assert(bool check,string text){
        if(!check)throw new Exception(text);
        Line("OK "+text);
    }
    static Task<string> Script(StudioWindow w,string code){
        return w.Browser.ExecuteScriptAsync(code);
    }
    static async Task Until(Func<bool> check,string label,int ms=23000){
        long begin=timer.ElapsedMilliseconds;
        while(!check()&&timer.ElapsedMilliseconds-begin<ms)await Task.Delay(90);
        Assert(check(),label);
    }
    static async Task TestJS(StudioWindow w,string js,string label,int ms=14500){
        long begin=timer.ElapsedMilliseconds;
        while(timer.ElapsedMilliseconds-begin<ms){
            if(await Script(w,"Boolean("+js+")")=="true"){Assert(true,label);return;}
            await Task.Delay(100);
        }
        Line("diagnostics "+await Script(w,"({state:document.readyState,home:document.getElementById('envLabel')?.textContent,ct:document.getElementById('ctBoard')?.hidden,sel:document.getElementById('caseSelect')?.value,err:document.getElementById('configError')?.textContent,dialogs:[...document.querySelectorAll('dialog[open]')].map(e=>e.id),title:document.title})"));
        throw new Exception(label);
    }
    static Task<string> Click(StudioWindow w,string key){return Script(w,"document.getElementById('"+key+"').click()");}
    static async Task Shot(StudioWindow w,string name){
        await Task.Delay(220);
        using(var f=File.Create(Path.Combine(m,name+".png")))await w.Browser.CapturePreviewAsync(CoreWebView2CapturePreviewImageFormat.Png,f);
    }
    static async Task<StudioWindow> Child(string suffix){
        await Until(()=>app.Children.Count==1&&app.Children[0].Loaded,"opened local "+suffix);
        var w=app.Children.Single();
        Assert(w.Browser.Source.Contains(suffix)&&app.Local(w.Browser.Source),"native window and local page");
        return w;
    }
    static async Task Download(StudioWindow w,string key,string ext){
        output="";
        await Click(w,key);
        await Until(()=>!String.IsNullOrEmpty(output)&&File.Exists(output)&&!app.HasTransfer(w)&&new FileInfo(output).Length>10,"saved "+ext);
        Assert(output.EndsWith(ext,StringComparison.OrdinalIgnoreCase),"correct export extension");
    }
    static async Task SetCase(string key){
        await Script(main,"(()=>{let e=document.getElementById('caseSelect');e.value='"+key+"';e.dispatchEvent(new Event('change',{bubbles:true}));})()");
        await TestJS(main,"document.querySelector('#caseSelect').value==='"+key+"'&&!document.querySelector('#ctBoard').hidden&&document.querySelector('#lpView0').width>50","native CT selection");
    }
    static async Task RepeatedHistory(StudioWindow child,string page){
        for(int n=1;n<=2;n++){
            await Script(child,"document.querySelector('a[href*=history]').click()");
            await TestJS(main,"location.hash==='#history'&&document.getElementById('historyDialog').open",page+" opens history "+n);
            await TestJS(main,"document.getElementById('historyDialog').textContent.includes('复用')&&"+
                "!document.getElementById('historyDialog').textContent.includes('开始模拟会新建任务')","history explains reuse");
            await Script(main,"document.querySelector('#historyDialog [data-close]').click()");
            await TestJS(main,"!document.getElementById('historyDialog').open",page+" closes history "+n);
        }
    }
    static async Task EmptyWater(){
        await Click(main,"flowWater");
        const string empty="document.getElementById('waterLab').open&&document.getElementById('wlPlan').options.length===0&&"+
            "document.getElementById('wlStatus').textContent.includes('请先导入带控制点的 RTPLAN')&&"+
            "['Plan','Group','Beam','Spectrum','Engine','Photons','Seed','Run','View','Slider','Play'].every(k=>document.getElementById('wl'+k).disabled)&&"+
            "!document.getElementById('wlHistory').disabled&&!document.getElementById('wlReview').disabled&&document.getElementById('wlError').hidden";
        await TestJS(main,empty,"no RTPLAN locks only plan-dependent water controls");
        await Script(main,"document.getElementById('wlSpectrum').dispatchEvent(new Event('change',{bubbles:true}))");
        await Task.Delay(1350);
        await TestJS(main,empty,"no RTPLAN survives spectrum change and status refresh");
        var previous=app.TestSave;
        int asked=0;
        app.TestSave=name=>{asked++;return null;};
        try{
            await Click(main,"wlReview");
            await TestJS(main,"document.getElementById('headReview').open","model review available without a plan");
            await Click(main,"hrTemplate");
            await Until(()=>asked==1&&!app.HasTransfer(main),"cancel template save once");
            await TestJS(main,"document.getElementById('hrStatus').textContent.includes('已请求下载')&&"+
                "!document.getElementById('hrStatus').textContent.includes('已导出')","cancelled template does not claim export success");
            Assert(!Directory.EnumerateFiles(folder).Any(),"cancelled template created no export");
        }finally{app.TestSave=previous;}
        await Click(main,"hrClose");await Click(main,"wlClose");
        await TestJS(main,"!document.getElementById('waterLab').open&&!document.getElementById('headReview').open","close model and water views");
    }
    static string testRoot, testData, testTemp;
    static bool Marked(string marker) {
        EventWaitHandle handle;
        if(!EventWaitHandle.TryOpenExisting(marker,out handle))return false;
        handle.Dispose();
        return true;
    }
    static void CheckPreferences() {
        const string stamp="LatticeMC-Studio.0150.rc3.user";
        Assert(Starter.SelectedCompute(testRoot,stamp,testRoot,"")==""
            && Starter.SelectedCompute(testRoot,stamp,testRoot,"auto")=="auto"
            && Starter.SelectedCompute(testRoot,stamp,testRoot,"g4-ubuntu")=="G4-Ubuntu"
            && Starter.SelectedCompute(testRoot,stamp,testRoot,"invalid")=="",
            "installer and desktop agree on compute mode");
        Assert(Starter.SelectedCompute(testRoot,stamp,testData,"")=="auto"
            && Starter.SelectedCompute(testRoot,"other",testRoot,"")=="auto",
            "unrelated installation ignored");
        bool managed,offline=false,incomplete=false,separate=false;
        Assert(Starter.ParseSaved("user|ready|"+testData,out managed)==testData && !managed,
               "recognized existing library");
        try{Starter.ParseSaved("user|"+Path.Combine(testData,"missing"),out managed);}
        catch(InvalidOperationException){offline=true;}
        try{Starter.ParseSaved("user|ready|"+folder,out managed);}
        catch(InvalidOperationException){incomplete=true;}
        try{Starter.PrepareData(t,false);}
        catch(InvalidOperationException){separate=true;}
        Assert(offline && incomplete && separate,"unavailable or unsafe data paths refused");
        Starter.CheckReadable(folder);
        Assert(!Directory.EnumerateFiles(folder,".lmc-write-*").Any(),"write check cleans its file");
    }
    static async Task CheckReconnection(){
        var prefix=@"Local\LatticeMC-Probe-"+Guid.NewGuid().ToString("N")+"-mode-";
        var requested=EngineHost.Mode("G4-Ubuntu","1",false);
        Assert(requested!=EngineHost.Mode("G4-Ubuntu","0",false)
            && requested==EngineHost.Mode("g4-ubuntu","1",false),"device-aware launch mode");
        using(var recovered=new EngineHost(testRoot,testData,testTemp,"G4-Ubuntu","1",false,prefix)){
            Assert(Marked(prefix+requested),"requested launch marker exists");
            recovered.Start(true);
            await recovered.Ready();
            Assert(recovered.Recovered && recovered.Pid==app.Host.Pid && recovered.ModeConflict
                   && recovered.ExistingViewer && recovered.Url==app.Address,
                   "restored original viewer without switching compute mode");
            Assert(!Marked(prefix+requested) && Marked(prefix+"viewer"),"recovered mode replaces requested launch marker");
        }
        Assert(!Marked(prefix+"viewer") && !app.Host.Ended,"marker released without stopping active service");
    }
    static async Task Body(){
        await Until(()=>app.Ready&&main.Loaded,"WebView2 document",40000);
        Assert(main.Browser.Profile.IsInPrivateModeEnabled&&!main.Browser.Settings.AreHostObjectsAllowed&&!main.Browser.Settings.IsWebMessageEnabled,"profile and script isolation");
        Assert(!app.Local("https://example.invalid/")&&!app.Local(app.Address+"../x")&&!app.Local(new Uri(Application.ExecutablePath).AbsoluteUri)&&!app.Local(app.Origin+"/wrong/"),"navigation restricted");
        Assert(!app.Host.Recovered&&main.Opacity==0&&!main.ShowInTaskbar,"isolated hidden viewer");
        await CheckReconnection();
        int count=id==null?2:3;
        await TestJS(main,"document.getElementById('caseSelect')?.options.length==="+count+
            " && document.querySelector('#envLabel')?.textContent==='浏览模式'","viewer startup and "+count+" synthetic cases");
        await TestJS(main,"document.getElementById('run').disabled&&!document.getElementById('addCase').disabled","viewer compute and import controls");
        await TestJS(main,"document.documentElement.scrollWidth<=innerWidth+1","layout");
        await Shot(main,"workbench");
        await Click(main,"experiments");var bulk=await Child("experiments.html");
        await TestJS(bulk,"document.readyState==='complete'","batch page ready");
        await RepeatedHistory(bulk,"batch");bulk.Close();
        await Click(main,"review");var review=await Child("review.html");
        await TestJS(review,"document.readyState==='complete'","comparison page ready");
        await RepeatedHistory(review,"comparison");
        await Script(review,"location.href="+Json.Serialize(app.Address));
        await Until(()=>app.Children.Count==0&&main.Loaded,"return from child to same workbench");
        await Script(main,"window.open('https://example.invalid/','_blank','noopener');");await Task.Delay(350);
        Assert(app.Children.Count==0,"external link blocked");
        await SetCase(ct);
        await TestJS(main,"document.getElementById('openPlan').disabled","CT only disables layout");
        await Task.Delay(500);
        await EmptyWater();
        await SetCase(full);
        await TestJS(main,"!document.getElementById('openPlan').disabled && document.getElementById('lpRoiList').children.length>0","RTSTRUCT overlays and layout enabled");
        await Task.Delay(550);await Shot(main,"ct");
        await Click(main,"flowWater");
        await TestJS(main,"document.getElementById('waterLab').open&&document.getElementById('wlPlan').options.length===1&&"+
            "!document.getElementById('wlSpectrum').disabled&&document.getElementById('wlBeam').options.length>1&&"+
            "document.getElementById('wlMU').textContent!=='—'&&document.getElementById('wlError').hidden","RTPLAN restores water preview and spectrum controls");
        await Click(main,"wlClose");
        await Script(main,"window.layerStart=document.getElementById('lpCaption0').textContent");
        Line("CT widgets "+await Script(main,"[...document.getElementById('lpGrid').querySelectorAll('output,span,input')].map(e=>e.id+' '+(e.value||e.textContent)).slice(0,12)"));
        await Script(main,"(()=>{const c=document.getElementById('lpView0');window.oldLayer=c.toDataURL();c.dispatchEvent(new WheelEvent('wheel',{deltaY:120,clientX:200,clientY:200,bubbles:true,cancelable:true}));})()");
        await TestJS(main,"window.layerStart!==document.getElementById('lpCaption0').textContent&&window.oldLayer!==document.getElementById('lpView0').toDataURL()","wheel changes axial image");
        await Script(main,"document.getElementById('lpView0').dispatchEvent(new MouseEvent('dblclick',{bubbles:true}))");
        await TestJS(main,"document.querySelector('#lpGrid.single')","double click expand");
        await Script(main,"document.getElementById('lpView0').dispatchEvent(new MouseEvent('dblclick',{bubbles:true}))");
        await TestJS(main,"!document.querySelector('#lpGrid.single')","double click restore");
        main.Full(true);Assert(main.FormBorderStyle==FormBorderStyle.None,"desktop fullscreen");
        main.Full(false);Assert(main.FormBorderStyle==FormBorderStyle.Sizable,"restore window");
        await Click(main,"rtOpen");
        await TestJS(main,"!document.getElementById('rtPanel').hidden&&document.getElementById('rtDose').options.length>0","RTPLAN / RTDOSE panel");
        await Shot(main,"plan");
        await TestJS(main,"!document.getElementById('rtPlay').disabled","RTPLAN control points");
        await Script(main,"window.cpStart=document.getElementById('rtIndex').value;document.getElementById('rtPlay').click()");
        await TestJS(main,"window.cpStart!==document.getElementById('rtIndex').value","control point playback",4200);
        await Script(main,"if(document.getElementById('rtPlay').textContent==='暂停')document.getElementById('rtPlay').click()");
        await Click(main,"rtOpen");
        await Click(main,"openPlan");
        await TestJS(main,"document.getElementById('planDialog').open && !document.getElementById('lpWork').inert && !document.getElementById('lpCheck').disabled && document.getElementById('lpOwner').options.length===2","lattice editor");
        await Script(main,"document.querySelector('#lpTools [data-tool=add]').click()");
        await TestJS(main,"document.querySelector('#lpTools [data-tool=add]').getAttribute('aria-pressed')==='true'","select add tool");
        await Script(main,"document.querySelector('#lpTools [data-tool=pick]').click()");
        await TestJS(main,"document.querySelector('#lpTools [data-tool=pick]').getAttribute('aria-pressed')==='true'","restore positioning tool");
        await Shot(main,"editor");
        await Click(main,"lpClose");
        await TestJS(main,"!document.getElementById('planDialog').open","close editor");
        if(id!=null)await CheckExports();
        Assert(app.Alerts.Count==0,"no native warnings");
        Assert(app.Children.Count==0,"close secondary windows");
    }
    static async Task CheckExports(){
        await Script(main,"window.open('results/"+id+"/report.html','_blank','noopener')");
        var report=await Child("report.html");
        await TestJS(report,"document.getElementById('csv') && document.getElementById('json')","report exports ready");
        await Shot(report,"report");
        await Download(report,"csv",".csv");await Download(report,"json",".json");report.Close();
        await Script(main,"location.hash='#evaluate/"+id+"'");
        await TestJS(main,"document.getElementById('evaluation').open&&document.getElementById('evExport')?.href.includes('dose.npz')","dose evaluation",32000);
        await Shot(main,"evaluation");
        await Download(main,"evExport",".npz");
    }
    static async void Run(){
        try{await Body();Line("PASS user flow");status=0;}
        catch(Exception ex){
            Line("ERROR "+ex.GetType().Name+" "+ex.Message+" "+ex.StackTrace);
            foreach(string w in app.Alerts)Line("warning "+w);
            status=1;
        }
        foreach(var w in app.Children.ToArray())w.Close();
        if(!app.Finishing){main.Close();await Task.Delay(1000);}
    }
    [STAThread] public static int Main(string[] args){
        Console.OutputEncoding=Encoding.UTF8;
        t=Path.GetDirectoryName(Application.ExecutablePath);
        string e=Path.GetDirectoryName(t);m=Path.Combine(e,"verify");log=Path.Combine(m,"ui.log");
        File.WriteAllText(log,"");
        if(args.Length!=1)throw new ArgumentException("Usage: UIProbe.exe APP_DIRECTORY");
        string root=Path.GetFullPath(args[0]);
        string data=Path.Combine(t,"合成影像 资料"),temp=Starter.Folder(data,"temporary");
        folder=Starter.Folder(t,"exports");
        var ids=Json.Deserialize<Dictionary<string,object>>(File.ReadAllText(Path.Combine(m,"fixture.json")));
        ct=(string)ids["ct_only"];full=(string)ids["ct_rt"];id=(string)ids["id"];
        if(!Regex.IsMatch(ct,@"\Act[a-z0-9]{2,32}\z")||!Regex.IsMatch(full,@"\Act[a-z0-9]{2,32}\z")||
           (id!=null&&!Regex.IsMatch(id,@"\A[0-9]{8}-[0-9]{6}-[a-f0-9]{8}\z")))
            throw new InvalidDataException("Invalid synthetic fixture identifiers.");
        Application.EnableVisualStyles();Application.SetCompatibleTextRenderingDefault(false);
        Application.SetUnhandledExceptionMode(UnhandledExceptionMode.ThrowException);
        try{
            testRoot=root;testData=data;testTemp=temp;
            CheckPreferences();
            CoreWebView2Environment.SetLoaderDllFolderPath(t);
            using(var backend=new EngineHost(root,data,temp,"","0",true))
            using(var signal=new EventWaitHandle(false,EventResetMode.AutoReset))
            using(var session=new DesktopSession(backend,signal,Starter.Folder(temp,"WebView2-Probe"),true)){
                app=session;main=app.Main;
                app.Verify=()=>{};
                app.TestSave=(name)=>{output=Path.Combine(folder,Path.GetFileName(name));return output;};
                main.Shown+=(s,arg)=>Run();
                try{Application.Run(main);}
                finally{
                    if(session.Started&&!backend.Ended&&!backend.Recovered)backend.AskExit();
                }
                foreach(string warning in app.Alerts)Line("alert "+warning);
                if(app.Result!=0||app.Alerts.Count!=0)status=1;
                Assert(backend.Ended&&!File.Exists(Path.Combine(data,".studio-session")),"window close stopped HTTP service");
            }
        }catch(Exception ex){Line("EXCEPTION "+ex.GetType().Name+" "+ex.Message+" "+ex.StackTrace);status=1;}
        Line("status "+status);
        return status;
    }
}
