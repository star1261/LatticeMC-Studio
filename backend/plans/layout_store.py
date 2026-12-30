"""Append-only local plan versions, independent of the imported CT directory."""
from __future__ import annotations

from copy import deepcopy
import os
import re
import secrets

import layout_model as lm
import records
import settings as st

check=st.check
REV=r"v[0-9]{8}[.]json"


def directory(root,key,pattern,create=False):
    check(isinstance(key,str) and re.fullmatch(pattern,key),"方案目录标识错误。")
    if create:(root/key).mkdir(exist_ok=True)
    return records.folder(root,key,pattern)


def location(ctx,uid=None,create=False):
    root=directory(ctx.case.parent.parent,"plans","plans",create)
    folder=directory(root,ctx.case.name,st.CASE_ID,create)
    return directory(folder,uid,lm.PLAN_ID,create) if uid is not None else folder


def revisions(folder):
    ids=sorted(int(p.name[1:9]) for p in folder.iterdir() if re.fullmatch(REV,p.name))
    check(not ids or (ids[0]==1 and ids[-1]==len(ids)),"方案历史缺少版本，请保留并检查原有文件。")
    return ids


def envelope(ctx,uid,revision):
    check(type(revision) is int and 1<=revision<=99999999,"方案版本编号无效。")
    folder=location(ctx,uid)
    data=st.read(records.regular(folder/f"v{revision:08d}.json"))
    plan=ctx.validate(data["plan"])
    check(data["schema"]==1 and plan["id"]==uid and plan["revision"]==revision
          and data["sha256"]==lm.digest(plan),"方案版本与内容摘要不匹配。")
    return data


def chain(ctx,uid,ids):
    previous=None
    for revision in ids:
        row=envelope(ctx,uid,revision)
        check(row["parent"]==previous,"方案版本链与前一版本不一致。")
        previous=row["sha256"]
        yield row


def verified(ctx,uid,revision=None):
    ids=revisions(location(ctx,uid))
    check(ids and (revision is None or type(revision) is int and revision in ids),
          "未找到所选方案的指定版本。")
    for row in chain(ctx,uid,ids[:revision]):
        pass
    return row


def load(ctx,uid,revision=None):
    return verified(ctx,uid,revision)["plan"]


def catalog(ctx):
    base=ctx.case.parent.parent/"plans"/ctx.case.name
    if not os.path.lexists(base):return []
    out=[]
    for p in sorted(location(ctx).iterdir()):
        if not re.fullmatch(lm.PLAN_ID,p.name):continue
        ids=revisions(location(ctx,p.name))
        for row in chain(ctx,p.name,ids):
            plan=row["plan"]
            revision=plan["revision"]
            out.append(dict(id=p.name,name=plan["name"],revision=revision,latest=revision==ids[-1],
                            count=len(plan["spheres"]),sha256=row["sha256"]))
    return out


def save(ctx,plan,*,copy_as=None):
    """Publish atomically on the same volume. Concurrent changes never overwrite."""
    updated=deepcopy(ctx.validate(plan))
    check(st.sha(ctx.case/"case.json")==ctx.sha,"原始病例已改变，请先重新核对。")
    parent=origin=None
    if copy_as is not None:
        if updated["revision"]:
            source=verified(ctx,updated["id"],updated["revision"])
            origin=dict(id=updated["id"],revision=updated["revision"],sha256=source["sha256"])
        updated.update(id=lm.plan_id(),revision=0,name=copy_as)
    ctx.require(updated)
    rev=updated["revision"]
    folder=location(ctx,updated["id"],create=True)
    ids=revisions(folder)
    check(rev==len(ids),"此方案已有更新版本，请载入最新版本或另存为副本。")
    if rev:
        prior=verified(ctx,updated["id"],rev)
        if prior["plan"]==updated:return prior["plan"]
        parent=prior["sha256"]
    updated["revision"]+=1
    ctx.validate(updated)
    data=dict(schema=1,plan=updated,sha256=lm.digest(updated),parent=parent,origin=origin)
    new=folder/f"v{rev+1:08d}.json"
    temp=folder/(".save-"+secrets.token_hex(12))
    with temp.open("xb") as f:
        f.write(st.canonical(data))
        f.flush()
        os.fsync(f.fileno())
    try:
        if os.name=="nt":
            # Windows rename fails if the revision already exists.
            temp.rename(new)
        else:
            os.link(temp,new)
    except FileExistsError:
        raise ValueError("保存时方案已有新版本，请重新载入或另存为副本。") from None
    finally:
        temp.unlink(missing_ok=True)
    check(envelope(ctx,updated["id"],rev+1)==data,"方案写入后核验失败。")
    return updated


def require_snapshot(ctx,cfg):
    if "plan" in cfg:
        plan=cfg["plan"]
        check(load(ctx,plan["id"],plan["revision"])==plan,
              "计算方案未保存或版本不符，请先保存当前编辑。")
        ctx.require(plan)
