"""Cross-result isolation and equivalence of fixed-run incremental checkpoints."""
import hashlib
from pathlib import Path
import sys
from types import SimpleNamespace as NS
import unittest
from unittest.mock import patch

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import server
import settings as st
import study_job
import study_measure
import study_report


class ReportCacheTest(unittest.TestCase):
    def test_publish_only_verified_image(self):
        for scored in (True,False):
            for fault in (3,OSError("unavailable"),2):
                with self.subTest(scored=scored,fault=fault):
                    app=NS(completed=Path,cases=Path("synthetic"))
                    v=server.ResultView(app)
                    cfg={"scoring":{}} if scored else {}
                    renderer=study_report if scored else server.display
                    with (patch.object(server.records,"regular",side_effect=lambda p:p),
                          patch.object(server,"read",return_value={}),
                          patch.object(st,"validated",return_value=cfg),
                          patch.object(server.records,"verify",side_effect=lambda p,c:p.name),
                          patch.object(renderer,"Images",side_effect=lambda p,c,m:"pixels-"+m) as images,
                          patch.object(server,"signature",side_effect=[1,1,2,fault,1,1])):
                        self.assertEqual(v.resolve("A"),(Path("A"),"pixels-A"))
                        if fault==2:
                            self.assertEqual(v.resolve("B"),(Path("B"),"pixels-B"))
                        else:
                            with self.assertRaises(OSError if isinstance(fault,OSError) else ValueError):
                                v.resolve("B")
                        self.assertEqual(v.resolve("A"),(Path("A"),"pixels-A"))
                        self.assertEqual(images.call_count,3 if fault==2 else 2)


class FixedRunTest(unittest.TestCase):
    def context(self,engine="gpu",packets=1600,adaptive=False,**scoring):
        cfg=dict(phantom="case",engine=engine,scoring=scoring,adaptive=adaptive,
                 packets=packets,points=[[0.,0.,0.]]*33)
        regs=[NS(meta=dict(index=i,limit=None if i==3 else .05,grams=i+1.,
                           state="partial" if i==1 else "full",role="site" if i<2 else "target"))
              for i in range(5)]
        return NS(cfg=cfg,regions=regs,group=lambda kind:regs[0 if kind=="core" else 1])

    def advance(self,ctx,sig,prior,packets=100):
        hashes={a:{study_job.SIGNALS:hashlib.sha256(x).hexdigest()} for a,x in sig.items()}
        return study_job._ordinary_status(ctx,sig,prior,hashes,{"packets":packets})

    def test_prefixes_resume_and_mutation(self):
        rng=np.random.default_rng(15)
        for engine in ("cpu","gpu","pair"):
            ctx=self.context(engine)
            raw={a:rng.uniform(.5,1.,(32,5)) for a in st.modes(ctx.cfg)}
            for x in raw.values():x[:,4]=0.
            prior={"segments":0}
            for n in range(1,16):
                if n==9:ctx=self.context(engine)
                sig={a:x[:2*n] for a,x in raw.items()}
                prior=self.advance(ctx,sig,prior)
                self.assertEqual(prior,study_measure.status(ctx,sig,n))
            next(iter(raw.values()))[0,0]+=1
            with self.assertRaises(ValueError):
                self.advance(ctx,raw,prior)

    def test_uninterrupted_and_variable_lengths(self):
        ctx=self.context(packets=950)
        ctx.regions[1].meta["state"]="full"
        raw=np.ones((19,5))
        prior={"segments":0}
        for n,size in enumerate(st.segment_plan(ctx.cfg),1):
            sig={"gpu":raw[:2*n+(size==150)]}
            prior=self.advance(ctx,sig,prior,size)
            self.assertEqual(prior,study_measure.status(ctx,sig,n))
        self.assertTrue(prior["met"])
        for ctx in (self.context(adaptive=True),self.context(segment_packets=200)):
            size=st.segment_plan(ctx.cfg)[0]
            sig={"gpu":raw[:size//50]}
            self.assertEqual(self.advance(ctx,sig,{"segments":0},size),
                             study_measure.status(ctx,sig,1))
            self.assertFalse(hasattr(ctx,"_fixed_rse"))


if __name__=="__main__":
    unittest.main()
