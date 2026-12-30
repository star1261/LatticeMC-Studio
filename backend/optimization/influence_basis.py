"""Direction-at-a-time reader for independently checked energy components."""
from __future__ import annotations

import numpy as np
from scipy import sparse

import influence_cache as cache
import settings as st
import study_job
from settings import check


class Basis:
    """Every angle contains exactly one row per spot in original plan order."""
    def __init__(self,space,entries,progress=lambda:None):
        self.space=space
        self.n=len(space.index)
        self.angles=24
        self.rows=self.angles*space.spots
        self.count=len(entries)
        self.progress=progress
        check(0<self.count<=100 and len({e["engine"] for e in entries})==1 and
              len({e["seed"] for e in entries})==self.count,
              "同一组分量只能使用一个计算版本和不重复的历史。")
        self.scale=space.scale/(space.segment_photons*self.count)/space.mass
        self.baseline=np.zeros(self.n)
        self.parts=[]
        for entry in entries:
            progress()
            seed=entry["seed"]
            check(cache.segment(space,seed)==entry,"分量计分已变化，不能继续筛选。")
            folder=cache.directory(space)/str(seed)
            k=study_job.array(folder/cache.FILES[0],(entry["entries"],),"<u4")
            v=study_job.array(folder/cache.FILES[1],k.shape)
            self.baseline+=study_job.array(folder/cache.FILES[2],(self.n,))
            offsets=np.searchsorted(k,np.arange(self.rows+1,dtype="i8")*self.n)
            self.parts.append((k,v,offsets))
        self.baseline*=self.scale

    def directions(self):
        """Build only one sparse direction at a time, not a dense global dose array."""
        count=self.space.spots
        for first in range(0,self.rows,count):
            self.progress()
            last=first+count
            block=None
            for keys,mev,index in self.parts:
                lo,hi=index[first],index[last]
                columns=(keys[lo:hi]%self.n).astype("i4")
                row=sparse.csr_matrix((mev[lo:hi],columns,index[first:last+1]-lo),shape=(count,self.n))
                block=row if block is None else block+row
            # Copy before scaling: a single segment may use read-only mapped data.
            block=block.copy()
            block.data*=self.scale[block.indices]
            yield slice(first,last),block

    def signals(self,features):
        """Project physical dose onto a small set of mass and profile weights."""
        check(features.shape[1]==self.n,"优化目标与研究体素不一致。")
        output=np.empty((features.shape[0],self.rows))
        total=np.zeros(self.n)
        for place,block in self.directions():
            output[:,place]=(features@block.T).toarray()
            total+=np.asarray(block.sum(axis=0)).ravel()
        check(np.allclose(total,self.baseline,rtol=2e-12,atol=1e-14) and
              np.allclose(output.sum(axis=1),features@self.baseline,rtol=2e-12,atol=1e-14),
              "分量剂量与原始评分不一致，暂停筛选。")
        return output

    def doses(self,coefficients):
        """Yield new dose arrays in proposal order with bounded working memory."""
        c=np.asarray(coefficients,dtype="f8")
        check(c.ndim==2 and c.shape[1]==self.rows and np.isfinite(c).all() and np.all(c>0)
              and np.allclose(c.sum(1),self.rows,atol=1.e-10,rtol=1.e-13),
              "通量非正、非法或未保持总光子数。")
        width=max(1,(64<<20)//(8*self.n))
        for i in range(0,len(c),width):
            proposals=c[i:i+width]
            result=np.zeros((len(proposals),self.n))
            for place,block in self.directions():
                result+=(block.T@proposals[:,place].T).T
            for y in result:
                self.progress()
                check(np.all(np.isfinite(y)) and y.min()>=0,"重组剂量含有非法数值。")
                yield y
