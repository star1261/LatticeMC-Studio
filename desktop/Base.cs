// Windows x64 starter for the local research workbench.
using System;
using System.Collections.Generic;
using System.Diagnostics;
using System.Drawing;
using System.IO;
using System.Linq;
using System.Security.AccessControl;
using System.Security.Cryptography;
using System.Security.Principal;
using System.Text;
using System.Text.RegularExpressions;
using System.Threading;
using System.Windows.Forms;
using System.Reflection;
[assembly:AssemblyTitle("LatticeMC Studio")]
[assembly:AssemblyDescription("晶格放疗研究工作台 · WebView2 桌面版 RC3")]
[assembly:AssemblyVersion("0.15.0.3")]
[assembly:AssemblyFileVersion("0.15.0.3")]

internal static partial class Starter {
    const string Title="LatticeMC Studio";
    static readonly string Base=Path.GetFullPath(AppDomain.CurrentDomain.BaseDirectory);
    static string Data, Distro="", Index="0";
    static bool Hidden, View, Verify;
    static string Hash(string file) {
        using(var s=File.OpenRead(file))using(var sha=SHA256.Create())
            return BitConverter.ToString(sha.ComputeHash(s)).Replace("-","").ToLowerInvariant();
    }
    static void Safety(bool ok,string cause){if(!ok)throw new InvalidOperationException(cause);}
    static bool Under(string value,string parent) {
        return (value.TrimEnd('\\')+"\\").StartsWith(parent.TrimEnd('\\')+"\\",StringComparison.OrdinalIgnoreCase);
    }
    static string DDriveDefault() {
        string user=WindowsIdentity.GetCurrent().User.Value;
        return Path.Combine(@"D:\LatticeMC-Data", Id(user).Substring(0,16).ToLowerInvariant());
    }
    static string AppDataDefault(){
        return Path.Combine(Environment.GetFolderPath(Environment.SpecialFolder.LocalApplicationData),"LatticeMC-Studio","UserData");
    }
    static bool IsManagedPath(string path){
        string norm=Path.GetFullPath(path).TrimEnd('\\');
        return String.Equals(norm,DDriveDefault(),StringComparison.OrdinalIgnoreCase) ||
               String.Equals(norm,AppDataDefault(),StringComparison.OrdinalIgnoreCase);
    }
    static string DefaultData() {
        string secondary=AppDataDefault();
        var disk=DriveInfo.GetDrives().FirstOrDefault(d=>d.Name.Equals(@"D:\",StringComparison.OrdinalIgnoreCase)&&d.DriveType==DriveType.Fixed&&d.IsReady);
        if(disk!=null && disk.DriveFormat=="NTFS"){
            var primary=DDriveDefault();
            if(Directory.Exists(primary) || !Directory.Exists(secondary))return primary;
        }
        return secondary;
    }
    internal static string PrepareData(string path,bool managed) {
        var sid=WindowsIdentity.GetCurrent().User;
        Safety(Regex.IsMatch(path,@"^[a-zA-Z]:[\\/]"),"请使用本机磁盘上的数据目录。");
        path=Path.GetFullPath(path).TrimEnd('\\');
        Safety(path.Length>3 && path.Length<142 && !Under(path,Base) && !Under(Base,path),"资料目录应与程序分开，建议使用较短的本机路径。");
        var volume=new DriveInfo(Path.GetPathRoot(path));
        Safety(volume.DriveType==DriveType.Fixed && volume.IsReady,"请选择本机固定磁盘。");
        for(var i=new DirectoryInfo(path);i!=null;i=i.Parent)if(i.Exists)
            Safety((i.Attributes&FileAttributes.ReparsePoint)==0,"为保护资料，请勿使用链接或重定向目录。");
        if(!Directory.Exists(path)){
            Directory.CreateDirectory(Path.GetDirectoryName(path));
            var sec=new DirectorySecurity();
            sec.SetAccessRuleProtection(true,false);
            var inherit=InheritanceFlags.ContainerInherit|InheritanceFlags.ObjectInherit;
            foreach(var user in new SecurityIdentifier[]{sid,new SecurityIdentifier(WellKnownSidType.LocalSystemSid,null)})
                sec.AddAccessRule(new FileSystemAccessRule(user, FileSystemRights.FullControl,inherit,PropagationFlags.None,AccessControlType.Allow));
            Directory.CreateDirectory(path,sec);
        }
        if(managed){
            var acl=Directory.GetAccessControl(path);
            Safety(sid.Equals(acl.GetOwner(typeof(SecurityIdentifier))) && acl.AreAccessRulesProtected,"默认资料目录权限有变化，请核对权限或另选专用目录。");
        }
        CheckReadable(path);
        return path;
    }
    static void VerifyFiles(){
        string list=Path.Combine(Base,"Desktop.sha256");
        Safety(File.Exists(list)&&Hash(list)==BuildIdentity.Desktop,"本机程序清单不匹配。请完整解压同一版本。");
        var seen=new HashSet<string>(StringComparer.OrdinalIgnoreCase);
        foreach(string line in File.ReadLines(list,Encoding.UTF8)){
            Safety(line.Length>66 && line.Substring(64,2)=="  ","程序清单格式异常。");
            string rel=line.Substring(66);
            string file=Path.GetFullPath(Path.Combine(Base,rel.Replace('/','\\')));
            Safety(Under(file,Base)&&seen.Add(file)&&File.Exists(file) && (File.GetAttributes(file)&FileAttributes.ReparsePoint)==0 && Hash(file)==line.Substring(0,64),
                   "程序文件缺失或已损坏，请重新解压。"+Environment.NewLine+rel);
        }
        foreach(string name in new[]{"Desktop","Studio"}){
            var dirs=new Stack<string>();dirs.Push(Path.Combine(Base,name));
            while(dirs.Count>0){
                string next=dirs.Pop();
                Safety((File.GetAttributes(next)&FileAttributes.ReparsePoint)==0,"请使用完整解压的程序目录。");
                foreach(string file in Directory.EnumerateFiles(next)){
                    string ext=Path.GetExtension(file).ToLowerInvariant();
                    if(ext==".ini"||ext==".db")continue;
                    Safety(seen.Contains(Path.GetFullPath(file)),"程序目录有额外文件。请解压到新的空文件夹，资料仍保留在外部。");
                }
                foreach(string i in Directory.EnumerateDirectories(next))dirs.Push(i);
            }
        }
    }
}
