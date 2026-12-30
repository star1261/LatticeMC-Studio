"""Offline tests for paired dose review including correlated blocks and missing coverage."""
from pathlib import Path
import sys
import tempfile
import unittest
from copy import deepcopy

import numpy as np

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent),str(HERE)]
import experiment_plan
import influence_api as api
import influence_basis as basis
import influence_fixture as fixture
import influence_metrics as metrics
import influence_verify as verify
import influence_weights as weights
import records
import settings as st
import study_job


class Comparison(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp=tempfile.TemporaryDirectory(ignore_cleanup_errors=True)
        cls.addClassCleanup(tmp.cleanup)
        app,ctx,plan,params=fixture.create(Path(tmp.name))
        cls.app=app
        space=cls.space=fixture.regions.Space(ctx.case,plan,params["selected"],[],0.)
        keys=fixture.cache.seeds(params["seed"],4)
        fixture.fabricated(space,keys)
        task=app.influence.action(dict(action="start",ref=api.reference(plan),params=params))["task"]
        app.influence.worker.join(18)
        review=api.read_review(app,task["id"])[1]
        candidate,=review["holdout"]["reviewed"]
        cls.proof=dict(id=task["id"],kind="uniformity",segments=24)
        spec=app.influence.action(dict(action="verification",**cls.proof))["spec"]
        _,preview=experiment_plan.prepare(app,spec)
        key=app.influence.action(dict(action="register",digest=preview["digest"],**cls.proof))["id"]
        cls.batch,cls.state=experiment_plan.read(app,key)
        cls.rows=[]
        cls.projection=verify.Projection(space)
        matrix=basis.Basis(space,[fixture.cache.segment(space,k) for k in keys])
        signals=list(matrix.doses([np.ones(96),weights.coefficients(candidate)]))
        for item,dose in zip(cls.batch["tasks"],signals,strict=True):
            path=app.results/item["job"]
            (path/"gpu").mkdir(parents=True)
            component=space.mass*dose*(space.segment_photons/space.scale)
            energy=component[None,:]*(np.arange(24)[:,None]+12.)/23.5
            blocks=np.stack((energy*.25,energy*.75),axis=1).reshape(48,-1)
            full=np.zeros(space.ctx.n,dtype="<f4")
            full[space.index]=dose
            study_job.output(path/"gpu.f32",full,"<f4")
            study_job.output(path/study_job.INDEX,space.index,"<i4")
            study_job.output(path/"gpu"/study_job.BLOCKS,blocks)
            files={k:st.sha(path/k) for k in ("gpu.f32",study_job.INDEX,"gpu/"+study_job.BLOCKS)}
            st.write(path/records.RECEIPT,dict(files=files))
            cls.state["done"][path.name]=st.sha(path/records.RECEIPT)
            cls.rows.append(dict(job=path.name,seed=item["seed"],photons=24*space.segment_photons,
                                 actual_packets=2400,arms=dict(gpu=dict(dose_sha256=files["gpu.f32"]))))

    def test_two_matched_full_doses(self):
        proof=verify.evaluate(self.app,self.batch,self.state,self.rows)
        self.assertEqual(proof["decision"],"improved")
        self.assertEqual(len(proof["paired"]["targets"]),2)
        self.assertLess(proof["paired"]["primary"]["interval"][1],0.)
        self.assertAlmostEqual(proof["paired"]["targets"][0]["changes"]["core_cv"]["delta"],0.)
        self.assertEqual(proof["paired"]["draws"],4096)
        self.assertFalse(proof["machine_verified"])
        self.assertEqual(proof["violations"],[])

    def test_reference_and_budget_must_match(self):
        for field in ("seed","photons","actual_packets"):
            rows=deepcopy(self.rows)
            rows[1][field]+=1
            with self.assertRaises(ValueError):verify.evaluate(self.app,self.batch,self.state,rows)
        batch=deepcopy(self.batch)
        batch["influence"]["digest"]="a"*64
        with self.assertRaises(ValueError):verify.evaluate(self.app,batch,self.state,self.rows)
        with self.assertRaises(ValueError):verify.evaluate(self.app,self.batch,self.state,self.rows[:1])

    def test_matched_counts_and_primary_selection(self):
        reps=verify.sample_weights(24)
        self.assertEqual(reps.shape,(4097,24))
        self.assertTrue(np.all(reps.sum(axis=1)==24))
        self.assertTrue(np.all(reps[0]==1.))
        self.assertTrue(np.array_equal(reps,verify.sample_weights(24)))
        raw={0:np.ones((4097,5)),1:np.ones((4097,5))}
        raw[1][:,0]=.1
        test=deepcopy(raw)
        test[0][:,0]=.2
        test[1][:,0]=1.05
        def mock(x):
            return dict(targets=[dict(index=i,label=str(i),balls=2,**dict(zip(verify.FIELDS,a[0],strict=True))) for i,a in x.items()])
        ret=verify.paired([mock(raw),mock(test)],[raw,test],"core_cv")
        self.assertAlmostEqual(ret["primary"]["delta"],.05)
        self.assertGreater(ret["primary"]["interval"][0],0)
        self.assertLess(ret["targets"][0]["changes"]["core_cv"]["interval"][1],0.)
        with self.assertRaises(ValueError):verify.paired([mock(raw),mock(raw)],[raw,test],"core_cv")

    def test_missing_profiles_not_zero_filled(self):
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)
            (path/"gpu").mkdir()
            ids=self.projection.keep[1:]
            study_job.output(path/study_job.INDEX,ids,"<i4")
            study_job.output(path/"gpu"/study_job.BLOCKS,np.ones((8,len(ids))))
            files={k:st.sha(path/k) for k in (study_job.INDEX,"gpu/"+study_job.BLOCKS)}
            with self.assertRaises(verify.NoInterval):self.projection.archive(path,files,4)
            files[study_job.INDEX]="f"*64
            with self.assertRaisesRegex(ValueError,"已改变"):self.projection.archive(path,files,4)
        with self.assertRaises(verify.NoInterval):
            self.projection.endpoints(np.zeros((4,len(self.projection.keep))),np.ones((1,4)))
