// Data selection and installation preferences for Windows desktop sessions.
using System;
using System.IO;
using System.Linq;
using System.Windows.Forms;
using Microsoft.Win32;

internal static partial class Starter {
    const string OptionsKey=@"Software\LatticeMC\Studio";
    const string InstallKey=@"Software\Microsoft\Windows\CurrentVersion\Uninstall\LatticeMC.Studio.0150rc3";
    const string Preference="DataLocation";
    static bool explicitLocation,autoLocation,persistLocation,gpuSpecified;
    static string PendingLocation;

    internal static string SelectedCompute(string dir,string publisher,string location,string value) {
        if(publisher!="LatticeMC-Studio.0150.rc3.user" || String.IsNullOrWhiteSpace(location) ||
            !String.Equals(dir.TrimEnd('\\'),location.TrimEnd('\\'),StringComparison.OrdinalIgnoreCase))return "auto";
        if(value=="auto")return value;
        return new[]{"Ubuntu-24.04","Ubuntu","G4-Ubuntu"}.FirstOrDefault(
            name=>String.Equals(name,value,StringComparison.OrdinalIgnoreCase)) ?? "";
    }
    static void LoadComputeChoice() {
        if(View || Distro!="")return;
        using(var k=Registry.CurrentUser.OpenSubKey(InstallKey)){
            if(k==null)return;
            var mode=SelectedCompute(Base,k.GetValue("StudioSetup") as string,k.GetValue("InstallLocation") as string,
                                     k.GetValue("Compute","auto") as string);
            if(mode=="")View=!gpuSpecified;
            else if(mode!="auto")Distro=mode;
        }
    }
    static string ReadLocation() {
        using(var k=Registry.CurrentUser.OpenSubKey(OptionsKey)){
            var saved=k==null?"":k.GetValue(Preference,"",RegistryValueOptions.DoNotExpandEnvironmentNames) as string;
            Safety(saved!=null,"无法读取已保存的资料目录，请重新选择。");
            return saved;
        }
    }
    static void Persist(string path,bool managed) {
        using(var k=Registry.CurrentUser.CreateSubKey(OptionsKey))
            k.SetValue(Preference,(managed?"auto|":"user|")+(HasLibrary(path)?"ready|":"")+path,RegistryValueKind.String);
    }
    internal static void RememberData(){
        if(!persistLocation || Hidden || explicitLocation || String.IsNullOrEmpty(Data))return;
        persistLocation=false;
        try {Persist(Data,autoLocation);}
        catch(Exception){Warn("无法记住本次资料目录。下次启动前可用 --data 指定原目录。\n"+Data);}
    }
    static bool HasLibrary(string path) {
        return Directory.Exists(Path.Combine(path,"cases")) && Directory.Exists(Path.Combine(path,"results"));
    }
    internal static string ParseSaved(string value,out bool managed) {
        managed=value.StartsWith("auto|",StringComparison.Ordinal);
        Safety((managed || value.StartsWith("user|",StringComparison.Ordinal)) && value.Length>5,
               "保存的资料目录无效，请重新选择。");
        bool ready=value.Substring(5).StartsWith("ready|",StringComparison.Ordinal);
        string path=value.Substring(ready?11:5);
        Safety(Directory.Exists(path) && (!ready || HasLibrary(path)),"原资料目录暂时不可用或内容不完整。请检查磁盘，或手动选择已有的资料目录。\n"+path);
        return path;
    }
    static string SelectData(string current) {
        using(var choose=new FolderBrowserDialog()){
            choose.Description="选择专用资料目录（应包含 cases、results，或选择新空目录）。沿用目录现有权限，请避免共享目录。";
            if(!String.IsNullOrEmpty(current)&&Directory.Exists(current))choose.SelectedPath=current;
            if(choose.ShowDialog()!=DialogResult.OK)return null;
            var picked=choose.SelectedPath;
            Safety(Directory.Exists(picked),"请选择可用的资料目录。");
            Safety(!Directory.EnumerateFileSystemEntries(picked).Any() || HasLibrary(picked),
                "请选择包含 cases 与 results 的资料根目录，或使用新的空目录。");
            return PrepareData(picked,IsManagedPath(picked));
        }
    }
    internal static void LocationDialog() {
        if(Hidden || String.IsNullOrEmpty(Data))return;
        string detail="当前资料目录\n"+Data;
        if(explicitLocation)detail+="\n\n本次启动指定了 --data。更改默认位置只影响没有指定目录的启动入口。";
        if(!String.IsNullOrEmpty(PendingLocation))detail+="\n\n已选下次默认目录\n"+PendingLocation;
        if(MessageBox.Show(detail+"\n\n更改下次打开的默认目录？不会搬移病例、结果或中断当前任务。",
                           "工作台资料目录",MessageBoxButtons.YesNo,MessageBoxIcon.Question,
                           MessageBoxDefaultButton.Button2)!=DialogResult.Yes)return;
        try {
            var picked=SelectData(Data);
            if(picked==null)return;
            if(MessageBox.Show("保存为下次启动的默认目录？\n"+picked,"工作台资料目录",
                    MessageBoxButtons.OKCancel,MessageBoxIcon.Question,MessageBoxDefaultButton.Button2)!=DialogResult.OK)return;
            Persist(picked,IsManagedPath(picked));persistLocation=false;PendingLocation=picked;
        } catch(Exception ex) {Warn(DataError(ex));}
    }
    static string DataError(Exception ex){
        return ex is InvalidOperationException?ex.Message:"资料目录无法读写，请检查磁盘可用性和权限。";
    }
    internal static void CheckReadable(string folder){
        string test=Path.Combine(folder,".lmc-write-"+Guid.NewGuid().ToString("N"));
        using(var stream=new FileStream(test,FileMode.CreateNew,FileAccess.ReadWrite,FileShare.None,1,FileOptions.DeleteOnClose)){
            stream.WriteByte(1);
            stream.Flush();
        }
    }
    static string ChooseData(){
        explicitLocation=!String.IsNullOrEmpty(Data);
        if(explicitLocation)return PrepareData(Data,IsManagedPath(Data));
        string path=null;
        try {
            var stored=ReadLocation();
            autoLocation=true;
            if(stored!=""){
                path=ParseSaved(stored,out autoLocation);
                persistLocation=!stored.Substring(5).StartsWith("ready|",StringComparison.Ordinal);
            }
            else{
                path=DefaultData();
                persistLocation=true;
            }
            autoLocation=autoLocation || IsManagedPath(path);
            return PrepareData(path,autoLocation);
        } catch(Exception e) {
            // Never silently switch to an empty workspace if a known library is offline.
            if(Hidden)throw;
            autoLocation=false;
            if(MessageBox.Show(DataError(e)+"\n\n手动选择专用资料目录？取消将退出，不更改原位置。",
                    "资料目录不可用",MessageBoxButtons.OKCancel,MessageBoxIcon.Warning,
                    MessageBoxDefaultButton.Button2)!=DialogResult.OK)return null;
            var picked=SelectData(path);
            persistLocation=picked!=null;
            autoLocation=picked!=null && IsManagedPath(picked);
            return picked;
        }
    }
}
