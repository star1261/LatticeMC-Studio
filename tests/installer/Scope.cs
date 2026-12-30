using System;
using System.IO;

// Only compiled into test executables. No registry paths come from callers.
internal static class TestScope {
    internal static readonly string Sandbox, Proof, Key, Dist;
    static TestScope(){
        var id=Guid.ParseExact(Environment.GetEnvironmentVariable("LATTICEMC_QA_RUN"),"N").ToString("N");
        var dir=new DirectoryInfo(AppDomain.CurrentDomain.BaseDirectory);
        if(!dir.Name.StartsWith("qa-") || dir.Parent.Name!="installer")
            throw new InvalidOperationException("Run the installer tests from a dedicated build root.");
        var root=dir.Parent.Parent.FullName;
        Sandbox=dir.FullName.TrimEnd(Path.DirectorySeparatorChar);
        Proof=Path.Combine(root,"verify","setup",id);
        Dist=Path.Combine(root,"dist");
        if(!Directory.Exists(Proof) || !File.Exists(Path.Combine(root,".studio-build")))
            throw new InvalidOperationException("Missing installer test scope.");
        Key=@"Software\LatticeMC_Studio_QA_"+id;
    }
}
