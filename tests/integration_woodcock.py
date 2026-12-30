"""Opt-in Windows/WSL smoke test. Uses generated CT in temporary folders only."""
from pathlib import Path
import tempfile,sys,json
import synthetic_ct as demo
import settings as st
import workbench,measure,records,longjob

def quiet(*args):
    pass

def main():
    with tempfile.TemporaryDirectory(prefix="studio-flight-",dir=Path(__file__).resolve().parents[2]) as temp:
        root=Path(temp)/"demo"
        demo.create(root)
        records.initialize(root)
        for pitch in (6,3):
            virtual=pitch==3
            case,_=demo.prepare(root,virtual=virtual,pitch=pitch)
            cases=root/"cases"
            for mode in (["standard","woodcock"] if not virtual else ["woodcock"]):
                config=dict(st.example(cases,case.name),packets=100,threads=12,engine="pair" if pitch==6 else "gpu")
                if mode=="woodcock":config["flight"]=mode
                if virtual:config.update(packets=200,long_run=True)
                path=records.request(root/"results",cases,config)
                try:
                    if st.is_long(config):
                        longjob.execute(path,cases,config,workbench.launch,quiet,quiet)
                    else:
                        workbench.launch(path,quiet)
                        m=measure.evaluate(path,cases,config)
                        records.finalize(path,cases,m,compact=True)
                    records.verify(path,cases)
                    result=st.read(path/"measurement.json")
                    st.check(len(result["precision_review"])==4,"Missing precision review")
                    f=result["devices"]["gpu"]["flight"]
                    st.check(f["mode"]==mode,"GPU flight mismatch")
                    if mode=="woodcock":st.check(f["real"]>0,"Missing Woodcock activity")
                    print(pitch,mode,config["engine"],result["devices"]["gpu"]["photons"],f,flush=True)
                    if not virtual:
                        cpu=result["devices"]["cpu"]
                        if mode=="standard":
                            cpudose=cpu["total_mev"]
                        else:
                            st.check(abs(cpudose-cpu["total_mev"])<1e-7*cpudose,"CPU reference changed")
                except Exception:
                    for name in ["driver.log","gpu/run.log","cpu/run.log","build.log"]:
                        log=path/name
                        if log.exists():print(name,log.read_text(errors="replace")[-650:])
                    raise

if __name__=="__main__":
    main()
