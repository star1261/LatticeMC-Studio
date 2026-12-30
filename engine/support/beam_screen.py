"""Create a local, immutable-source path review starting at a native CT voxel.

Example from Studio:
  python -B support/beam_screen.py RESULT --anchor 244 298 48 --output review.html

The XYZ indices are one-based. Only the three anchor planes and adjacent
planes are embedded. Geometric screening uses the original mask, coordinates
and beam apertures, even when the offline CT preview has fewer slices.
"""
from __future__ import annotations

import argparse
from base64 import b64encode
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from support import beam_pair
import calibration
import records
import settings as st
import study_report


class Review(study_report.Images):
    def embed(self,*,live=False):
        # Reuse the report's validated native slicing, metadata and encoder.
        frames=super().embed(live=True)
        st.check(frames["gtv"],"完整靶区掩膜超出离线报告限制，请从工作台查看。")
        frames.update(live=False,startCoverage=True,previewPath="even30",initial=self.anchor,ids=frames["detail_ids"],
                      ct=frames["detail_ct"])
        budget=0
        for offset in [0,-1,1,-2,2]:
            for d,axis in enumerate(("yz","xz","xy")):
                k=self.anchor[d]+offset
                if not 0<=k<self.shape[d]:continue
                data=b64encode(self.bytes(axis,k,detail=True)).decode("ascii")
                if offset and budget+len(data)>study_report.BUDGET:continue
                frames["data"][f"{axis}/{k}"]=data
                frames["stored"][axis].append(k)
                budget+=len(data)
        for layers in frames["stored"].values():layers.sort()
        return frames


def build(root,anchor,output):
    root=root.resolve(strict=True)
    output=output.resolve()
    cases=root.parent.parent/"cases"
    st.check(output.suffix.lower()==".html" and output.parent.is_dir()
             and not output.exists() and not output.is_relative_to(cases)
             and not output.is_relative_to(root.parent),"请另选病例和运行记录以外的新 HTML 文件。")
    record,dose=beam_pair.load(root)
    st.check(len(anchor)==3 and all(1<=k<=n<=1280 for k,n in zip(anchor,dose.shape)),
             "选择原 CT 范围内的 X、Y、Z 层号，离线每轴最多 1280 个体素。")
    cfg=record["config"]
    case=records.folder(cases,cfg["case_id"],st.CASE_ID)
    meta=st.read(case/"case.json")
    files=["scan.i16","ct-material.u8","gtv.bits"]
    if meta.get("calibration"):files.append(calibration.HU_FILE)
    st.check(st.sha(case/"case.json")==cfg["plan"]["case_sha256"] and
             all(st.sha(records.regular(case/k))==meta["hashes"][k] for k in files),
             "病例、体素或掩膜与已归档任务不符。")
    images=Review(root,cases,record)
    images.anchor=[int(q)-1 for q in anchor]
    html=study_report.render(study_report.fields(root,cases,record,live_images=images))
    with output.open("xb") as dst:dst.write(html)
    return dict(bytes=output.stat().st_size,photons=record["status"]["photons"],
                probe=float(dose[tuple(images.anchor)]),sha=st.sha(output))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("result",type=Path)
    parser.add_argument("--anchor",type=int,nargs=3,required=True,metavar=("X","Y","Z"))
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    print(build(args.result,args.anchor,args.output))
