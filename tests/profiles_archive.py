"""Verify legacy synthetic jobs unchanged, exercise the new schema in a temp tree."""
from __future__ import annotations

import argparse
from pathlib import Path
import shutil
import sys
import tempfile

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import records
import settings as st
import study_job
import study_profiles
import study_regions
import study_report


def verify(root,name):
    evidence=st.read(root/(name+".json"))
    job=records.folder(root/"results",evidence["job"])
    ref=st.sha(job/records.RECEIPT)
    cases=root/"cases"
    legacy=records.verify(job,cases)
    st.check("profiles" not in legacy,"此回归需要连线分析加入前的归档。")
    cfg=legacy["config"]
    extra=study_profiles.from_archive(job,legacy)
    ctx=study_regions.Context(cases,cfg)
    with tempfile.TemporaryDirectory(prefix="dose-profiles-") as temp:
        work=Path(temp)/job.name
        work.mkdir()
        # Only independent copies can receive the schema marker and test outputs.
        for rel in ["request.json",study_job.MASS,study_job.INDEX,*(a+".f32" for a in st.modes(cfg))]:
            if (job/rel).exists():shutil.copyfile(job/rel,work/rel)
        for arm in st.modes(cfg):shutil.copytree(job/arm,work/arm)
        version=st.read(job/"version.json")
        st.write(work/"version.json",dict(version,dose_profiles=study_profiles.SCHEMA))
        new=study_job.replay(work,ctx)
        st.check(new.pop("profiles")==extra and legacy==new,"新增分析改变了原有剂量或统计值。")
        new["profiles"]=extra
        st.write(work/"measurement.json",new)
        st.write(work/"positions.csv",study_job.table_bytes(new))
        st.write(work/"profiles.csv",study_profiles.csv_bytes(extra))
        st.check(study_job.validate_result(work,cases)==new,"新版本报告无法复算。")
        page=study_report.make(work,cases,new)
        st.check(b"@@PROFILE" not in page and b"@@EXTRA" not in page,"缺少报告组件。")
        with (work/"profiles.csv").open("ab") as output:output.write(b"wrong")
        try:study_job.validate_result(work,cases)
        except ValueError as err:st.check("近邻峰谷" in str(err),"未检测到分析表改动。")
        else:raise AssertionError("damaged profile exports must be rejected")
    st.check(st.sha(job/records.RECEIPT)==ref and records.verify(job,cases)==legacy,"旧归档被改变。")
    reasons={r["reason"] or r["uncertainty"] or "all" for line in extra["pairs"] for r in line["arms"].values()}
    print("PASS",name,legacy["storage"],len(extra["pairs"]),sorted(reasons),flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path",type=Path)
    parser.add_argument("trials",nargs="+")
    args=parser.parse_args()
    for case in args.trials:verify(args.path.resolve(),case)
