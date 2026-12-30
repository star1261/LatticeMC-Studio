"""Compare real CT histories across two different low-energy schedules.

Every integrated voxel crossing replaces exactly one global photon step.
Launch counts and per-run active tracks are not reaction counts.
"""
import io
import math
import zipfile
import measure
import settings as st
import study_job as sj


def match(left,right):
    logs=[z.read("run.log").decode("utf-8",errors="replace") for z in (left,right)]
    evidence=[measure.hybrid_counts(s,grouped="ct_grouped=" in s) for s in logs]
    st.check(sum("optical_faces" in e for e in evidence)==1,"需要一个跨材料组与一个原调度对照。")
    for key in ("centers.txt","ct-geometry.json","dose-grid.json","incident.csv",
                "packet-hashes.csv","photon-sequence.csv","spectrum.csv","gamma-nodes.csv",
                "compton-actions.csv","conversion-actions.csv","series-control.csv"):
        st.check(left.read(key)==right.read(key),f"两组的 {key} 不同。")
    if "ct-densities.txt" in left.namelist() or "ct-densities.txt" in right.namelist():
        st.check(left.read("ct-densities.txt")==right.read("ct-densities.txt"),"密度表已改变。")
    schedule={"gamma-actions":{"ported_steps"},
              "pool-blocks":{"first","last","photons"},
              "dispatch":{"steps","nonempty","peak","input_warps","output_warps"},
              "series":{"active","iterations","scored","cumulative_steps"}}
    sums={"batches":{"other","target","within","between"},
          "urban-actions":{"boundary_carry_MeV","subcut_carry_MeV"}}
    for table,variable in {**schedule,**sums}.items():
        a,b=[sj.rows(z,table+".csv") for z in (left,right)]
        st.check(len(a)==len(b)>0,f"{table} 条数不一致。")
        for x,y in zip(a,b,strict=True):
            st.check(x.keys()==y.keys() and variable<=x.keys(),f"{table} 字段不匹配。")
            for k in x:
                if k not in variable:
                    st.check(x[k]==y[k],f"{table} 的 {k} 已改变。")
                elif table in sums:
                    st.check(math.isclose(float(x[k]),float(y[k]),rel_tol=1e-12,abs_tol=1e-12),
                             f"{table} 的 {k} 能量不一致。")
    def expanded(s,e):
        hidden=e.get("optical_faces",e["same_steps"])
        active=int(measure.line_values(s,"bulk_steps=")["bulk_steps"])
        choices=int(measure.line_values(s,"gamma_port_steps=")["gamma_port_choices"])
        return (e["real"],e["nulls"],e["exits"],choices,
                e["soft"]+hidden,e["steps"]+hidden,active+hidden)
    a,b=[expanded(s,e) for s,e in zip(logs,evidence,strict=True)]
    st.check(a==b,"逐面展开后，光子、反应或总步数不一致。")
    return a


def archives(first,second):
    with zipfile.ZipFile(first/"gpu"/sj.PROOF) as a,zipfile.ZipFile(second/"gpu"/sj.PROOF) as b:
        st.check(a.namelist() and a.namelist()==b.namelist(),"两组输运归档分段不同。")
        for key in a.namelist():
            with zipfile.ZipFile(io.BytesIO(a.read(key))) as x,zipfile.ZipFile(io.BytesIO(b.read(key))) as y:
                match(x,y)
