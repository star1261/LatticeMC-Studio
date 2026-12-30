using System;
using System.IO;
using System.IO.Compression;
using System.Security.AccessControl;
using System.Security.Cryptography;
using System.Security.Principal;
using System.Collections.Generic;
using System.Linq;
using System.Threading;
using System.Text;
using System.Text.RegularExpressions;
using System.Reflection;
using System.Diagnostics;

internal sealed class Segment : Stream {
    readonly Stream input;
    readonly long start, size;
    long at;
    internal Segment(Stream source,long offset,long length){
        if(offset<0 || length<=0 || length>source.Length-offset)throw new InvalidDataException("安装包不完整，请重新获取原文件。");
        input=source;start=offset;size=length;
    }
    public override bool CanRead {get{return true;}}
    public override bool CanWrite {get{return false;}}
    public override bool CanSeek {get{return true;}}
    public override long Length {get{return size;}}
    public override long Position {get{return at;} set{Seek(value,SeekOrigin.Begin);}}
    public override int Read(byte[] b,int a,int count){
        input.Position=start+at;
        int n=input.Read(b,a,(int)Math.Min(count,size-at));at+=n;return n;
    }
    public override long Seek(long n,SeekOrigin origin){
        long next=checked(n+(origin==SeekOrigin.End?size:origin==SeekOrigin.Current?at:0));
        if(next<0 || next>size)throw new IOException("安装资源边界异常。");
        return at=next;
    }
    public override void Flush(){}
    public override void SetLength(long v){throw new NotSupportedException();}
    public override void Write(byte[] b,int a,int count){throw new NotSupportedException();}
}

internal static class Files {
    internal const string Launcher="LatticeMC Studio.exe", Helper="安装助手.exe", Guide="安装说明.html";
    internal const long Total=Identity.Stub+Identity.AppSize+Identity.ResourcesSize;
    internal static readonly string Self=Path.GetFullPath(Assembly.GetExecutingAssembly().Location);
    internal static readonly string Home=Path.GetDirectoryName(Self);
    internal static readonly StringComparer CI=StringComparer.OrdinalIgnoreCase;
    internal static void Need(bool ok,string why){if(!ok)throw new InvalidOperationException(why);}
    internal static string Hex(byte[] b){return BitConverter.ToString(b).Replace("-","").ToLowerInvariant();}
    internal static string Hash(string p){
        using(var f=File.OpenRead(p))using(var h=new SHA256Cng())return Hex(h.ComputeHash(f));
    }
    internal static Stream Resource(string key){return Assembly.GetExecutingAssembly().GetManifestResourceStream(key);}
    internal class Row {public string Group,Hash,Name;public long Size;}
    internal static readonly Dictionary<string,Row> Index=Inventory();
    static Dictionary<string,Row> Inventory(){
        var rows=new Dictionary<string,Row>(CI);
        using(var r=new StreamReader(Resource("Payload"),Encoding.UTF8)){
            string s;
            while((s=r.ReadLine())!=null){
                var a=s.Split('\t');
                Need(a.Length==4 && (a[0]=="App"||a[0]=="Resources") && Regex.IsMatch(a[1],"^[a-f0-9]{64}$"),"安装清单无效。");
                var row=new Row{Group=a[0],Hash=a[1],Size=Int64.Parse(a[2]),Name=a[3]};
                Need(!row.Name.Contains("\\") && row.Name.Split('/').All(SafePart) && row.Size>=0,"清单路径无效。");
                rows.Add(row.Name,row);
            }
        }
        Need(rows.Count==Identity.ExpectedFiles && rows.ContainsKey(Launcher),"安装清单不完整。");
        return rows;
    }
    internal static bool SafePart(string name){
        return name.Length>0 && name.Trim()==name && !name.EndsWith(".") && name.IndexOfAny(Path.GetInvalidFileNameChars())<0 &&
               !Regex.IsMatch(name,@"^(con|prn|aux|nul|conin\$|conout\$|com[0-9¹²³]|lpt[0-9¹²³])(\.|$)",RegexOptions.IgnoreCase);
    }
    internal static string Child(string root,string relative){
        var path=Path.GetFullPath(Path.Combine(root,relative.Replace('/','\\')));
        Need(path.StartsWith(root.TrimEnd('\\')+"\\",StringComparison.OrdinalIgnoreCase),"文件不在预期目录。");
        return path;
    }
    internal static bool Exists(string path){
        try{
            var a=File.GetAttributes(path);
            Need((a&FileAttributes.ReparsePoint)==0,"请勿使用符号链接、目录联接或重定向目录。");
            return true;
        }catch(FileNotFoundException){return false;}catch(DirectoryNotFoundException){return false;}
    }
    internal static void NoLinks(string path){
        for(var d=new DirectoryInfo(path);d!=null;d=d.Parent)Exists(d.FullName);
    }
    internal static string Target(string path,bool fresh){
        Need(!String.IsNullOrWhiteSpace(path) && Regex.IsMatch(path,@"^[A-Za-z]:\\"),"请选择本机磁盘的完整安装路径。");
        path=path.TrimEnd('\\');
        Need(path.Length>=4 && path.Length<=110 && path.Substring(3).Split('\\').All(SafePart) && path.IndexOfAny(new[]{';','\r','\n'})<0,"请用较短的本机目录，避开特殊字符和末尾空格。");
        path=Path.GetFullPath(path);
        DriveInfo vol=new DriveInfo(Path.GetPathRoot(path));
        Need(vol.IsReady && vol.DriveType==DriveType.Fixed && vol.DriveFormat=="NTFS","请使用本机固定 NTFS 磁盘。");
        NoLinks(path);
        foreach(string restricted in new[]{Path.Combine(vol.Name,"LatticeMC-Data"),Environment.GetFolderPath(Environment.SpecialFolder.Windows),
            Path.Combine(Environment.GetFolderPath(Environment.SpecialFolder.LocalApplicationData),"LatticeMC-Studio","UserData")}){
            Need(!(path+"\\").StartsWith(restricted.TrimEnd('\\')+"\\",StringComparison.OrdinalIgnoreCase),"请将程序装在系统和资料目录之外。");
        }
        if(fresh){
            Need(!Exists(path),"这个位置已有文件或目录。请改用新的子目录，原有内容会保留。");
            Need(vol.AvailableFreeSpace>=Index.Values.Sum(x=>x.Size)+128L*1024*1024,"安装盘空间不足，请至少留出 2.2 GB。");
            for(var d=new DirectoryInfo(Path.GetDirectoryName(path));d!=null;d=d.Parent)
                Need(!File.Exists(Path.Combine(d.FullName,Launcher)) && !File.Exists(Path.Combine(d.FullName,"Desktop.sha256")),"请在现有工作台目录之外安装。");
        }
        return path;
    }
    internal static void MakePrivate(string dir){
        Need(!Exists(dir),"目标已被占用。");
        var s=new DirectorySecurity();s.SetAccessRuleProtection(true,false);
        var owner=WindowsIdentity.GetCurrent().User;
        foreach(var who in new[]{owner,new SecurityIdentifier(WellKnownSidType.LocalSystemSid,null)})
            s.AddAccessRule(new FileSystemAccessRule(who,FileSystemRights.FullControl,InheritanceFlags.ObjectInherit|InheritanceFlags.ContainerInherit,PropagationFlags.None,AccessControlType.Allow));
        s.SetOwner(owner);
        Directory.CreateDirectory(dir,s); NoLinks(dir);
        var acl=Directory.GetAccessControl(dir);
        Need(acl.AreAccessRulesProtected && owner.Equals(acl.GetOwner(typeof(SecurityIdentifier))) && !Directory.EnumerateFileSystemEntries(dir).Any(),"无法建立私有安装目录。");
    }
    internal static void CheckExecutable(string folder){
        var app=Child(folder,Launcher);
        Need(Hash(app)==Index[Launcher].Hash,"程序入口校验未通过。");
        var pi=new ProcessStartInfo(app,"--check"){WorkingDirectory=folder,UseShellExecute=false,CreateNoWindow=true};
        using(var p=Process.Start(pi))Need(p.WaitForExit(120000)&&p.ExitCode==0,"程序完整性自检未通过。");
    }
    internal static void RemoveEmpty(string dir){
        try{if(Exists(dir)&&Directory.Exists(dir)&&!Directory.EnumerateFileSystemEntries(dir).Any())Directory.Delete(dir,false);}catch{}
    }
    internal static void Prune(string root,IEnumerable<string> relatives){
        var dirs=new HashSet<string>(CI);
        foreach(var name in relatives){
            for(string d=Path.GetDirectoryName(Child(root,name));!CI.Equals(d,root);d=Path.GetDirectoryName(d))dirs.Add(d);
        }
        foreach(var f in dirs.OrderByDescending(x=>x.Length))try{NoLinks(f);RemoveEmpty(f);}catch{}
        RemoveEmpty(root);
    }
}
internal sealed class Package {
    readonly string input;
    readonly Action<int,string> report;
    readonly CancellationToken cancel;
    readonly byte[] buf=new byte[1024*1024];
    readonly HashSet<string> written=new HashSet<string>(Files.CI);
    int last=-1;
    internal Package(string source,Action<int,string> progress,CancellationToken token){
        input=source;report=progress;cancel=token;
    }
    void Progress(int pos,string desc){
        cancel.ThrowIfCancellationRequested();
        if(pos!=last){report(pos,desc);last=pos;}
    }
    void VerifyPart(Stream f,string digest,int from,int end,string text){
        using(var hash=new SHA256Cng()){
            int count;
            while((count=f.Read(buf,0,buf.Length))>0){
                hash.TransformBlock(buf,0,count,null,0);
                Progress(from+(int)((end-from)*f.Position/f.Length),text);
            }
            hash.TransformFinalBlock(buf,0,0);
            Files.Need(f.Position==f.Length && Files.Hex(hash.Hash)==digest,"安装包校验未通过。请检查下载是否完整。");
            f.Position=0;
        }
    }
    FileStream Source(){
        var f=File.OpenRead(input);
        if(f.Length!=Files.Total){f.Dispose();throw new InvalidDataException("安装包大小不正确，请重新获取完整文件。");}
        return f;
    }
    void Verify(Stream f){
        VerifyPart(new Segment(f,Identity.Stub,Identity.AppSize),Identity.AppHash,0,6,"核对工作台安装包");
        VerifyPart(new Segment(f,Identity.Stub+Identity.AppSize,Identity.ResourcesSize),Identity.ResourcesHash,7,32,"核对 Geant4 物理资源");
    }
    internal void Check(){using(var f=Source()){Verify(f);Progress(100,"校验完成");}}
    void Put(string root,string name,Stream data,long length,string expected,Action<int> advance){
        string file=Files.Child(root,name),parent=Path.GetDirectoryName(file);
        Directory.CreateDirectory(parent);Files.NoLinks(parent);
        long saved=0;
        using(var dest=new FileStream(file,FileMode.CreateNew,FileAccess.Write,FileShare.None,131072)){
            written.Add(name);
            using(var hash=new SHA256Cng()){
                int count;
                while((count=data.Read(buf,0,buf.Length))>0){
                    cancel.ThrowIfCancellationRequested();
                    saved+=count;Files.Need(saved<=length,"文件尺寸异常。");
                    dest.Write(buf,0,count);hash.TransformBlock(buf,0,count,null,0);
                    advance(count);
                }
                hash.TransformFinalBlock(buf,0,0);
                Files.Need(saved==length && (expected==null || expected==Files.Hex(hash.Hash)),"安装文件校验未通过。"+name);
            }
        }
    }
    void Unpack(Stream f,string group,string root,int from,int end,string caption){
        long done=0,total=Files.Index.Values.Where(r=>r.Group==group).Sum(r=>r.Size);
        using(var zip=new ZipArchive(f,ZipArchiveMode.Read,true)){
            foreach(ZipArchiveEntry e in zip.Entries){
                const string prefix="LatticeMC-Studio/";
                Files.Need(e.FullName.StartsWith(prefix,StringComparison.Ordinal),"压缩包路径异常。");
                var name=e.FullName.Substring(prefix.Length);
                Files.Row row;
                Files.Need(Files.Index.TryGetValue(name,out row) && row.Name==name && row.Group==group && row.Size==e.Length && !written.Contains(name),"压缩包内容与清单不符。");
                using(var data=e.Open())Put(root,name,data,row.Size,row.Hash,n=>{done+=n;Progress(from+(int)((end-from)*done/total),caption);});
            }
        }
        Files.Need(done==total,"安装资源不完整。");
    }
    internal void Extract(string destination){
        string target=Files.Target(destination,true);
        string parent=Path.GetDirectoryName(target);
        using(var f=Source()){
            Verify(f);
            string path=Files.Child(parent,".lmc-"+Guid.NewGuid().ToString("N").Substring(0,14));
            Directory.CreateDirectory(parent);Files.NoLinks(parent);
            Files.MakePrivate(path);
            bool installed=false;
            try{
                Unpack(new Segment(f,Identity.Stub,Identity.AppSize),"App",path,33,61,"安装工作台和计算引擎");
                Unpack(new Segment(f,Identity.Stub+Identity.AppSize,Identity.ResourcesSize),"Resources",path,62,94,"安装 Geant4 公开物理资源");
                Files.Need(written.Count==Files.Index.Count,"安装文件不完整。");
                using(var guide=Files.Resource("Guide"))Put(path,Files.Guide,guide,guide.Length,Identity.Guide,n=>{});
                Put(path,Files.Helper,new Segment(f,0,Identity.Stub),Identity.Stub,null,n=>{});
                Progress(95,"执行启动程序完整性检查");
                Files.CheckExecutable(path);
                Progress(99,"完成安装");
                Files.NoLinks(parent);Files.Need(!Files.Exists(target),"安装位置已被占用，原文件保留。");
                Directory.Move(path,target);installed=true;
                report(100,"已安装工作台");
            }finally{
                if(!installed){
                    foreach(var name in written)try{var p=Files.Child(path,name);Files.NoLinks(p);File.Delete(p);}catch{}
                    Files.Prune(path,written);
                }
            }
        }
    }
}
