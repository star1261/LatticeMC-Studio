"""Opt-in WSL regression against local synthetic mixed1-s1. No patient scans."""
import csv,json,sys,tempfile,math
from pathlib import Path
studio=Path(__file__).resolve().parents[1]
base=studio.parents[1]
audit=base/"LatticeGPUAccuracy/step_audit"
trial=base/"GaiaTrial"
sys.path[:0]=[str(studio),str(audit),str(trial/"linux")]
import transport,settings as st,interface_model,water_ct



def target_bits():
    # The archived 300^3 mask selects [100, 200)^3, with Z packed least-significant bit first.
    # Each 100-bit row starts on bit 0 or bit 4 and occupies exactly 13 bytes.
    mask=bytearray(300**3//8)
    for x in range(100,200):
        for y in range(100,200):
            i,shift=divmod((x*300+y)*300+100,8)
            mask[i:i+13]=(((1<<100)-1)<<shift).to_bytes(13,"little")
    return bytes(mask)


def run():
    tag="mixed1-s1"
    ref=audit/"checks"/"profile-large1-s1"
    cfg=json.loads((ref/"config.json").read_bytes())
    ct=(50,interface_model.labels(50),target_bits())
    b=transport.Backend()
    with b.lock():
        b.doctor(include_nav=True)
        with tempfile.TemporaryFile() as log:
            b.log=log
            b.compile()
            for mode,path in [('standard',trial/'speed'/tag/'original'),('woodcock',trial/'woodcock'/tag/'delta')]:
                opts=dict(cfg)
                if mode=='woodcock':opts['flight']=mode
                with tempfile.TemporaryDirectory(dir=studio.parent) as td:
                    b.root=Path(td)
                    b.simulate(opts,ct,"gpu",1,2)
                    folder=b.root/"gpu"
                    water_ct.profile(folder,folder,opts["points"],opts["packets"])
                    interface_model.score(folder,folder)
                    for file in ['packet-hashes.csv','series.csv','gamma-actions.csv','gamma-nodes.csv']:
                        st.check((folder/file).read_bytes()==(path/file).read_bytes(),mode+' changed '+file)
                    for file in ['profile.csv','slabs.csv']:
                        def values(p):
                            with (p/file).open() as stream:return [float(r['MeV']) for r in csv.DictReader(stream)]
                        a,c=values(folder),values(path)
                        st.check(len(a)==len(c)>0 and all(math.isfinite(v) for v in a+c),file)
                        largest=max(abs(x-y) for x,y in zip(a,c))
                        print(mode,file,len(a),'maximum absolute difference in MeV',largest,flush=True)
                        st.check(all(math.isclose(x,y,rel_tol=1e-7,abs_tol=1.e-10) for x,y in zip(a,c)),file)
                    print(mode,'verified photons',st.photons_per_packet(opts['points'])*opts['packets'],flush=True)

if __name__=='__main__':run()
