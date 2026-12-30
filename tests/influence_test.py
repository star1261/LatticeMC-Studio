"""Numerical, cache, controller and isolation checks for local ideal-beam studies."""
from __future__ import annotations

from copy import deepcopy
from pathlib import Path
import sys
import tempfile
import threading
import unittest
from unittest.mock import patch

import numpy as np

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent),str(HERE)]
import experiment_plan
import experiment_queue
import influence_api as api
import influence_cache as cache
import influence_fixture as f
import influence_input as contract
import influence_metrics as metrics
import influence_regions as regions
import influence_screen as screen
import influence_weights as weights
import layout_api
import layout_model as lm
import layout_store
import records
import server
import settings as st
import workbench


class Algebra(unittest.TestCase):
    def test_bounded_support(self):
        self.assertEqual(contract.sizes(2645217,43271,33)["keys"],34270632)
        for args in ((0,1,2),(10,11,2),(5,2,1),(1<<27,1<<27,64),(True,1,2)):
            with self.assertRaises(ValueError):contract.sizes(*args)

    def test_energy_recomposition_and_corruption(self):
        from types import SimpleNamespace
        space=SimpleNamespace(index=np.arange(4),capacity=contract.sizes(9,4,3))
        k=np.array([0,3,7,10],dtype="<u4")
        v=np.array([2.,3.,5.,1.])
        ref=np.array([2.,0.,1.,8.])
        self.assertEqual(cache.recompose(k,v,ref,space),0.)
        for ids,values,b in ((k[:3],v[:3],ref),(k,v,ref+[0,1.e-30,0,0]),
                             (k,v*1.00001,ref),(np.array([0,3,3,10]),v,ref),
                             (k,np.array([2.,0.,8.,1.]),ref),(k,v*np.nan,ref),
                             (k[::-1],v[::-1],ref)):
            with self.assertRaises(ValueError):cache.recompose(ids,values,b,space)

    def test_measured_roundoff_and_false_certificates(self):
        from types import SimpleNamespace
        from fractions import Fraction
        space=SimpleNamespace(index=np.arange(2),capacity=contract.sizes(2,2,3))
        # Contributions below an ULP at the current grid value. The
        # component and the ordinary tally both receive all increments.
        keys=np.array([0,2],dtype="<u4")
        tiny=2.**-43
        rows=[2048.]+[tiny]*64
        ordinary=0.
        component=0.
        ledger=0.
        for i,v in enumerate(rows):
            prior=ordinary
            ordinary,eg=cache.block_sum(ordinary,v)
            self.assertEqual(Fraction(prior)+Fraction(v),Fraction(ordinary)+Fraction(eg))
            if i:
                component,ec=cache.block_sum(component,v)
            else:ec=0.
            ledger+=eg-ec
        v=np.array([rows[0],component])
        ref=np.array([ordinary,0.])
        self.assertGreater(abs(v.sum()-ordinary),1.e-12)
        with self.assertRaises(ValueError):cache.recompose(keys,v,ref,space)
        audit=np.array([[ledger,0.],[0.,0.],[len(rows),0.]])
        raw,err=cache.recompose(keys,v,ref,space,audit)
        self.assertEqual(raw,64*tiny)
        self.assertEqual(err,0.)
        # A one-ULP wrong energy, a missing certificate, implausible
        # deposits and an out-of-range correction must not get through.
        with self.assertRaises(ValueError):
            cache.recompose(keys,v+[np.spacing(v[0]),0.],ref,space,audit)
        for col,val in [(0,0.),(0,1.e-5),(0,np.nan),(1,1.e-6),(2,1.),(2,66.5),(2,2**32)]:
            changed=audit.copy()
            changed[col,0]=val
            with self.assertRaises(ValueError):cache.recompose(keys,v,ref,space,changed)

    def test_two_block_residuals_with_exact_arithmetic(self):
        from fractions import Fraction
        rng=np.random.default_rng(34571)
        a,b=np.exp2(rng.uniform(-35.,18.,(2,16384)))
        summed,bits=cache.block_sum(a,b)
        self.assertTrue(np.array_equal(summed,a+b))
        self.assertGreater(np.count_nonzero(bits),7000)
        for i in range(0,len(a),17):
            self.assertEqual(Fraction(a[i])+Fraction(b[i]),Fraction(summed[i])+Fraction(bits[i]))

    def test_disjoint_segments_and_gap_partition(self):
        keys=cache.seeds(10**9,100)
        self.assertEqual(len(set(keys)),100)
        prior={key for i,key in enumerate(keys) if i in (0,3,50,81)}
        expected=[k for k in keys if k not in prior]
        found=list(cache._gaps(keys,prior))
        self.assertEqual([k for g in found for k in g],expected)
        self.assertTrue(all(g==cache.seeds(g[0],len(g)) and len(g)<=25 for g in found))
        self.assertEqual(list(cache._gaps(keys,set(keys))),[])
        for i in (0,-1,True,1.5,10**9+1):
            with self.assertRaises(ValueError):cache.seeds(i,4)

    def test_physical_voxel_edges(self):
        mask=np.zeros((5,4,7),dtype=bool)
        mask[1:4,1:3,2:6]=True
        test=regions.Obstacle(dict(spacing_mm=[2,3,6],first_center_rel_mm=[0,0,0]),mask)
        self.assertEqual(test.distance([4,3,12]),0.)
        self.assertEqual(test.distance([1,1.5,9]),0.)
        self.assertAlmostEqual(test.distance([-2,-2.5,9]),5.)
        self.assertAlmostEqual(test.distance([7,7.5,36]),3.)

    def test_rounding_respects_locks_and_target_totals(self):
        rng=np.random.default_rng(42)
        owners=np.array([0,0,0,1,1,1,2,2])
        locked=np.array([True,False,False,True,False,False,True,True])
        signals=rng.random((8,192))
        for r in weights.proposals(signals,[(x,"core") for x in owners],locked,"uniformity",owners):
            x=np.asarray(r["spots"])
            self.assertTrue((x[locked]==1000).all())
            self.assertEqual(sum(r["directions"]),24000)
            for i in range(3):self.assertEqual(np.sum(x[owners==i]-1000),0)
            self.assertAlmostEqual(weights.coefficients(r).sum(),192.)
        self.assertRaises(ValueError,weights.quantize,np.array([1.,1.1]),np.array([True,True]))


class Study(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp=tempfile.TemporaryDirectory(ignore_cleanup_errors=True)
        cls.addClassCleanup(tmp.cleanup)
        cls.app,cls.ctx,cls.plan,cls.params=f.create(Path(tmp.name))
        cls.ref=api.reference(cls.plan)
        cls.space=regions.Space(cls.ctx.case,cls.plan,[2,3,4],[],0.)

    def call(self,op,**kw):
        return server.change(self.app,"influence",dict(action=op,**kw))

    def test_queued_component_fields_keep_the_same_support(self):
        from unittest.mock import Mock
        if sys.platform=="win32":
            from types import ModuleType
            with patch.dict(sys.modules,{"fcntl":ModuleType("fcntl")}):
                import transport as tr
        else:
            import transport as tr
        with tempfile.TemporaryDirectory() as tmp:
            scratch=Path(tmp).resolve()
            run,paths,cfg=cache._prepare(scratch,self.space,cache.seeds(90004,2))
            b=tr.Backend.__new__(tr.Backend)
            b.session=tr.CTWorker(b)
            b.session.capacity=100
            b.exe=scratch/"gpu-engine"
            b.links=Mock()
            b.library_env=Mock(return_value={})
            b.free_vram=Mock(return_value=1<<36)
            b.cache_trial=0
            b.pool_trial="fast-grouped"
            b.density_nav=False
            b.check_cancel=Mock()
            prepared=[]
            for j,path in enumerate(paths):
                part,ct=tr.job_config(path)
                self.assertEqual(part,st.segment_config(cfg,j))
                if not j:b.influence=contract.read(run,part,ct)
                prepared.append(b.prepare(part,ct,"gpu",path))
                self.assertGreater(b.session.reserved,0)
                self.assertEqual((path/"gpu/support.u32").read_bytes(),self.space.index.tobytes())
            self.assertEqual(b.free_vram.call_count,1)
            self.assertEqual(prepared[0][2],prepared[1][2])
            # Even valid requests must not allow an altered support on
            # a subsequent field to reuse a resident GPU array.
            first,second=[item[1] for item in prepared]
            b.session.inputs=(tuple(sorted(prepared[0][2].items())),
                              {p.name:st.sha(p) for p in first.iterdir() if p.name!="phantom.json"})
            b.session.child=Mock()
            (second/"support.u32").write_bytes(b"changed")
            with self.assertRaises(tr.Problem):b.session.submit(*prepared[1][:3])
            b.session.child.stdin.write.assert_not_called()

    def test_short_workspace_and_cleanup(self):
        key=cache.directory(self.space,create=True)
        with cache._collection(key) as temp:
            p=Path(temp)
            self.assertEqual(p.parent,key.parent)
            self.assertNotIn(key.name,p.parts)
            q=p/"results"/records.identifier()/"staging"/records.identifier()/"gpu/g4-photon-source"
            q.mkdir(parents=True)
            (q/"LambdaGeneral10.GammaGeneralProc.gamma.dat").write_bytes(b"ok")
        self.assertFalse(p.exists())
        self.assertTrue(key.is_dir())
        with self.assertRaises(ValueError):
            with cache._collection(key.parent):pass

    def test_cleanup_retries_and_preserves_actual_cause(self):
        key=cache.directory(self.space,create=True)
        with patch.object(cache.tempfile,"TemporaryDirectory") as factory,patch.object(cache.time,"sleep") as sleep:
            obj=factory.return_value
            retry=OSError("directory busy")
            retry.winerror=145
            obj.cleanup.side_effect=[retry,None]
            with cache._collection(key):pass
            self.assertEqual(obj.cleanup.call_count,2)
            sleep.assert_called_once()
            obj.cleanup.side_effect=PermissionError("cleanup")
            with self.assertRaisesRegex(ValueError,"driver"):
                with cache._collection(key):raise ValueError("driver")
            with self.assertRaises(PermissionError):
                with cache._collection(key):pass

    def test_invalid_requests_and_stale_refs(self):
        for patch_data in (dict(revision=True),dict(sha256="a"*64),dict(id="../"),dict(case_id="../")):
            with self.assertRaises(ValueError):self.call("options",ref=dict(self.ref,**patch_data))
        for patch_data in (dict(selected=[1]),dict(selected=[2,2]),dict(selected=[],avoid=[2]),
                           dict(margin_mm=-1),dict(seed=None),dict(segments=0),dict(segments=7),
                           dict(segments=104),dict(segments=False),dict(path="bogus")):
            with self.assertRaises(ValueError):self.call("start",ref=self.ref,params=dict(self.params,**patch_data))
        self.assertFalse(self.app.influence.busy)
        with self.assertRaises(ValueError):self.call("review",id="..")
        with self.assertRaises(ValueError):self.call("status",unused=True)

    def test_native_shape_regions_and_geometry(self):
        res=self.call("options",ref=self.ref)
        self.assertEqual([r["name"] for r in res["organs"]],["Central","Distant","Edge"])
        self.assertEqual(res["locked"],1)
        self.assertEqual(self.space.owners,[0,1])
        self.assertEqual(len(self.space.targets),2)
        self.assertEqual(len(self.space.lines),2)
        self.assertEqual(len(self.space.organs),3)
        params=dict(index=0,shift_mm=1.,diameter_step_mm=1.,margin_mm=0.,avoid=[])
        with self.assertRaisesRegex(ValueError,"锁定"):
            self.call("geometry",ref=self.ref,params=params)
        with self.assertRaisesRegex(ValueError,"Central"):
            self.call("estimate",ref=self.ref,params=dict(self.params,avoid=[2]))
        result=self.call("geometry",ref=self.ref,params=dict(params,index=1,shift_mm=15.,avoid=[3]))["screen"]
        self.assertTrue(result["requires_transport"] and not result["machine_verified"])
        self.assertTrue(result["accepted"] and result["rejected"])
        for r in result["accepted"]:
            self.assertEqual(r["ball"]["uid"],self.plan["spheres"][1]["uid"])
            self.assertGreaterEqual(r["organ_gap_mm"],0)
            p=deepcopy(self.plan)
            p["spheres"][1]=r["ball"]
            self.assertEqual(lm.digest(p),r["digest"])
            self.assertTrue(self.ctx.require(p)["valid"])
        self.assertEqual(layout_store.load(self.ctx,self.plan["id"],1),self.plan)

    def test_no_pooling(self):
        a=dict(targets=[dict(index=i,label=str(i),d95=1.,mean=1.) for i in range(2)],
               organs=[dict(index=3,label="OAR",d2=2.,mean=1.)])
        b=deepcopy(a)
        b["targets"][0]["d95"]=.90
        b["targets"][1]["d95"]=2.
        b["organs"][0]["d2"]=2.2
        self.assertEqual([v["field"] for v in metrics.compare(a,b)],["d95","d2"])
        b["targets"].reverse()
        with self.assertRaises(ValueError):metrics.compare(a,b)

    def test_cache_scope_mutation_and_lock(self):
        space=self.space
        with cache.claim(space):
            with self.assertRaisesRegex(ValueError,"已有"):
                with cache.claim(space):pass
        with cache.claim(space):pass
        prior=space.key
        for item in (dict(case="b"*64),dict(beam="a"*64),dict(support="b"*64),dict(implementation="a"*64),
                     dict(grid={}),dict(centers=[]),dict(diameters=[]),dict(spectrum="b"*64)):
            self.assertNotEqual(prior,lm.digest(dict(space.source,**item)))
        f.fabricated(space,[5003])
        row=cache.segment(space,5003)
        self.assertEqual(row["seed"],5003)
        blob=cache.directory(space)/"5003"/cache.FILES[1]
        with blob.open("r+b") as file:file.write(b"bad")
        with self.assertRaisesRegex(ValueError,"已改变"):cache.segment(space,5003)

    def test_cancel_and_serialize(self):
        start=threading.Event()
        release=threading.Event()
        def fake(*args,stopped=None,**kwargs):
            start.set()
            release.wait(12)
            if stopped():raise workbench.Cancelled()
            raise AssertionError
        with patch.object(cache,"acquire",side_effect=fake):
            task=self.call("start",ref=self.ref,params=self.params)["task"]
            try:
                self.assertTrue(start.wait(12))
                self.assertEqual(self.app.snapshot()["influence"]["id"],task["id"])
                self.assertFalse(self.app.idle(0))
                self.assertTrue(self.app.linac.status()["other"])
                for action in (lambda:self.app.experiments.start("bogus"),lambda:self.call("cancel",id="other"),
                               lambda:self.call("start",ref=self.ref,params=self.params),
                               lambda:layout_api.action(self.app,dict(action="save",case_id=self.ref["case_id"],plan=self.plan))):
                    with self.assertRaises(ValueError):action()
                self.assertEqual(self.call("cancel",id=task["id"])["task"]["state"],"cancelling")
            finally:
                release.set()
                self.app.influence.worker.join(10)
        self.assertFalse(self.app.influence.busy)
        self.assertEqual(self.call("status")["task"]["state"],"cancelled")
        with self.assertRaises(ValueError):self.call("review",id=task["id"])

    def test_replay_copy_and_independent_queue(self):
        space=self.space
        keys=cache.seeds(self.params["seed"],4)
        f.fabricated(space,keys)
        with patch("workbench.launch",side_effect=AssertionError("must reuse cache")) as launch:
            task=self.call("start",ref=self.ref,params=self.params)["task"]
            self.app.influence.worker.join(18)
            self.assertEqual(self.call("status")["task"]["state"],"complete")
            launch.assert_not_called()
        k=task["id"]
        review=self.call("review",id=k)["review"]
        self.assertEqual(review["training"]["segments"],3)
        self.assertEqual(review["holdout"]["segments"],1)
        row,=review["holdout"]["reviewed"]
        self.assertTrue(row["accepted"] and row["conserve_by_target"])
        self.assertEqual(row["spots"][:2],[1000,1000])
        self.assertFalse(review["full_transport_verified"])
        self.assertFalse(review["machine_verified"])
        with self.assertRaises(ValueError):self.call("copy",id=k,kind="direction")
        copied=self.call("copy",id=k,kind="uniformity")["plan"]
        self.assertNotEqual(copied["id"],self.plan["id"])
        self.assertEqual(self.call("copy",id=k,kind="uniformity")["plan"],copied)
        self.assertEqual(layout_store.load(self.ctx,self.plan["id"],1),self.plan)
        proof=self.call("verification",id=k,kind="uniformity",segments=24)
        spec=proof["spec"]
        self.assertEqual(spec["plans"],[self.ref,api.reference(copied)])
        self.assertFalse(set(keys).intersection(cache.seeds(spec["seeds"][0],24)))
        batch,preview=experiment_plan.prepare(self.app,spec)
        self.assertEqual(len(batch["tasks"]),2)
        self.assertEqual(preview["cost"]["photons"],2*24*space.segment_photons)
        self.assertFalse(self.app.experiments.key)
        path=api.read_review(self.app,k)[0]/"review.json"
        with path.open("ab") as handle:handle.write(b" ")
        with self.assertRaisesRegex(ValueError,"摘要"):self.call("copy",id=k,kind="uniformity")

    def test_unsupported_source_and_duplicate_history(self):
        bad=deepcopy(self.plan)
        bad["spheres"][0]["weight"]=1.25
        with self.assertRaises(ValueError):api.options(self.ctx,bad,self.params)
        report=lambda desc:None
        with self.assertRaisesRegex(ValueError,"四组"):screen.screen(self.space,[{"seed":1,"engine":1}]*4,report,lambda:False)
        self.assertRaises(ValueError,weights.proposed_plan,self.space,
                          dict(spots=[950,1050,1000,1000],directions=[1000]*24))
        self.assertRaises(ValueError,weights.proposed_plan,self.space,
                          dict(spots=[1000,900,1100,1000],directions=[1000]*24,conserve_by_target=True))
