using System;
using System.IO;
using System.Diagnostics;
using System.Text;
using System.Net;
using System.Threading;
using System.Threading.Tasks;
using System.Text.RegularExpressions;

internal sealed class EngineHost:IDisposable{
    readonly string root,store,temp,linux,gpu,session,owner,python;
    readonly bool viewer;
    string ownerMode;
    readonly string modePrefix;
    EventWaitHandle modeSignal;
    // Keep duplicate-launch checks tied to the actual host, including a
    // recovered host whose mode differs from this invocation.
    internal void MarkMode(string next){
        if(modePrefix!=null && (modeSignal==null || ownerMode!=next)){
            var signal=new EventWaitHandle(false,EventResetMode.ManualReset,modePrefix+next);
            if(modeSignal!=null)modeSignal.Dispose();
            modeSignal=signal;
        }
        ownerMode=next;
    }
    internal bool ModeConflict {get;private set;}
    internal bool ExistingViewer {get;private set;}
    internal static string Mode(string distro,string device,bool browse){
        return browse?"viewer":Starter.Id("compute|"+distro.ToLowerInvariant()+"|"+device);
    }
    Process process;
    readonly TaskCompletionSource<string> address=new TaskCompletionSource<string>();
    internal string Url {get;private set;}
    internal string Error {get;private set;}
    internal bool Recovered {get;private set;}
    internal int Pid{get{return process==null?0:process.Id;}}
    internal bool Ended{get{try{return process!=null&&process.HasExited;}catch{return true;}}}
    internal static bool Valid(string url){
        return url!=null && Regex.IsMatch(url,@"\Ahttp://127\.0\.0\.1:[0-9]{2,5}/[A-Za-z0-9_-]{43}/\z");
    }
    internal EngineHost(string home,string data,string tmp,string distro,string device,bool browse,string prefix=null){
        root=home;store=data;temp=tmp;linux=distro;gpu=device;viewer=browse;
        python=Path.GetFullPath(Path.Combine(home,"Desktop","python.exe"));
        modePrefix=prefix;MarkMode(Mode(distro,device,browse));
        owner=Path.Combine(temp,"desktop-v3.owner");session=Path.Combine(data,".studio-session");
    }
    static string SmallText(string path){
        var f=new FileInfo(path);
        if(!f.Exists || f.Length>500 || (f.Attributes&FileAttributes.ReparsePoint)!=0)return "";
        return File.ReadAllText(path,Encoding.ASCII);
    }
    string Stamp(){return process.Id+"|"+process.StartTime.ToFileTimeUtc()+"|"+Starter.Id(Url)+"|"+ownerMode;}
    bool Recover(){
        // Attach only to this release's Python host and this data folder after a shell interruption.
        Process old=null;
        try{
            string[] info=SmallText(owner).Split('|');int id;long born;
            if(info.Length!=4||!Regex.IsMatch(info[3],@"\A(?:viewer|[A-F0-9]{64})\z")||!int.TryParse(info[0],out id)||!long.TryParse(info[1],out born))return false;
            string url=SmallText(session);if(!Valid(url)||Starter.Id(url)!=info[2])return false;
            old=Process.GetProcessById(id);
            if(old.HasExited||old.StartTime.ToFileTimeUtc()!=born||
                !String.Equals(Path.GetFullPath(old.MainModule.FileName),python,StringComparison.OrdinalIgnoreCase))return false;
            ModeConflict=ownerMode!=info[3];MarkMode(info[3]);ExistingViewer=ownerMode=="viewer";
            process=old;old=null;Url=url;Recovered=true;address.TrySetResult(url);return true;
        }catch{return false;}finally{if(old!=null)old.Dispose();}
    }
    internal void Start(bool window){
        if(window&&Recover())return;
        string work=Path.Combine(root,"Studio");
        var pi=new ProcessStartInfo(python,"-I -B -X utf8 -u server.py --no-browser"){
            WorkingDirectory=work,UseShellExecute=false,CreateNoWindow=true,RedirectStandardOutput=true,
            RedirectStandardError=true,StandardOutputEncoding=Encoding.UTF8,StandardErrorEncoding=Encoding.UTF8};
        var env=pi.EnvironmentVariables;env.Clear();
        foreach(string key in new[]{"SystemRoot","windir","COMSPEC","PROGRAMDATA","PROGRAMFILES","PROGRAMFILES(X86)","LOCALAPPDATA","APPDATA","HOMEDRIVE","HOMEPATH","USERDOMAIN","USERNAME","USERPROFILE","OS","PROCESSOR_ARCHITECTURE","NUMBER_OF_PROCESSORS"}){
            var val=Environment.GetEnvironmentVariable(key);if(!String.IsNullOrEmpty(val))env[key]=val;
        }
        env["PATH"]=Environment.SystemDirectory+";"+env["SystemRoot"];
        env["TMP"]=env["TEMP"]=env["TMPDIR"]=temp;
        env["LATTICE_DATA"]=store;env["LATTICE_RUNTIME"]=Path.Combine(root,"Engine");
        env["LATTICEMC_WSL"]=linux;env["LATTICEMC_GPU_INDEX"]=gpu;env["LATTICEMC_VIEWER"]=viewer?"1":"0";
        env["OPENBLAS_NUM_THREADS"]="1";env["OMP_NUM_THREADS"]="1";
        process=new Process{StartInfo=pi};
        process.OutputDataReceived+=(s,e)=>{
            if(Valid(e.Data))address.TrySetResult(e.Data);
        };
        process.ErrorDataReceived+=(s,e)=>{
            if(e.Data!=null&&e.Data.Length<=230&&Regex.IsMatch(e.Data,@"[\u4e00-\u9fff]")&&!e.Data.Contains("http"))Error=e.Data;
        };
        process.Start();process.BeginOutputReadLine();process.BeginErrorReadLine();
    }
    internal int Wait(){
        process.WaitForExit();
        if(process.ExitCode!=0 && !String.IsNullOrEmpty(Error)) Console.Error.WriteLine(Error);
        return process.ExitCode;
    }
    internal async Task Ready(){
        while(!address.Task.IsCompleted){
            if(Ended){
                int code=Wait();
                throw new InvalidOperationException(code==0?"已有工作台正在使用这份资料。请先从旧版工作台退出本地服务，再打开桌面版。":
                  Error??"工作台服务未能启动。请检查资料目录和程序文件。");
            }
            await Task.Delay(80);
        }
        Url=await address.Task;
        if(!Valid(Url)||SmallText(session)!=Url)throw new InvalidOperationException("未能核对本次工作台会话。");
        if(!Recovered){
            // Store only a PID, a start timestamp and a digest, never the capability URL.
            string tmp=owner+"."+Guid.NewGuid().ToString("N");
            try{
                using(var s=new StreamWriter(new FileStream(tmp,FileMode.CreateNew,FileAccess.Write,FileShare.None),Encoding.ASCII))s.Write(Stamp());
                if(File.Exists(owner))File.Replace(tmp,owner,null);else File.Move(tmp,owner);
            }catch{try{File.Delete(tmp);}catch{}}
        }
    }
    internal enum Shutdown {Done,InUse,NotReady}
    internal Shutdown AskExit(){
        if(Ended)return Shutdown.Done;
        if(!Valid(Url))return Shutdown.NotReady;
        try{
            if(SmallText(session)!=Url)return Ended?Shutdown.Done:Shutdown.NotReady;
            var req=WebRequest.CreateHttp(Url+"api/quit");
            req.Proxy=null;req.AllowAutoRedirect=false;req.KeepAlive=false;
            req.Method="POST";req.Timeout=5000;req.ReadWriteTimeout=5000;
            req.Headers["Origin"]=new Uri(Url).GetLeftPart(UriPartial.Authority);
            req.Headers["X-Lattice"]="1";req.ContentType="application/json";req.ContentLength=2;
            using(var stream=req.GetRequestStream())stream.Write(new byte[]{123,125},0,2);
            using(var reply=(HttpWebResponse)req.GetResponse())if(reply.StatusCode!=HttpStatusCode.OK)return Shutdown.NotReady;
            return process.WaitForExit(5000)?Shutdown.Done:Shutdown.NotReady;
        }catch(WebException e){
            using(var resp=e.Response as HttpWebResponse)if(resp!=null && resp.StatusCode==HttpStatusCode.BadRequest)return Shutdown.InUse;
        }catch{}
        return Ended?Shutdown.Done:Shutdown.NotReady;
    }
    public void Dispose(){
        if(modeSignal!=null){modeSignal.Dispose();modeSignal=null;}
        if(process==null)return;
        try{if(Ended && Valid(Url) && SmallText(owner)==Stamp())File.Delete(owner);}catch{}
        process.Dispose();
    }
}
