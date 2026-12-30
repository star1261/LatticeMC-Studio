"""Transport-free acceptance tests for the regional-v1 stop and replay boundary."""
from __future__ import annotations

import copy
import hashlib
import json
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np

STUDIO = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(STUDIO))
import dosegrid
import geometry
import lattice_precision_monitor as policy
import lattice_precision_online as online
from lattice_precision_live import LiveRSE
import scoring
import settings as st
import study_job
import study_measure
import study_regions

LINE = dict(id="1–2",owner=0,direction="Y",samples=5,offset=0,step_mm=1.,
            left=[0],gap=[2,1,3],right=[4])
STABLE = [20.,1.5,1.,1.5,20.]


def monitor(arms=("gpu",),budget=50):
    return policy.Monitor(arms=arms,budget=budget,regions=[],lines=[LINE],scale=1.,
                          mass=np.ones(5),lookup=np.arange(5)[:,None],weights=np.ones((5,1)))


def push(m,data=STABLE,streak=2):
    values = np.asarray(data,dtype=float).reshape(-1,1,5)
    m.advance(np.broadcast_to(values,(len(m.arms),2,5)),streak,int(streak==0))


def fixture(mode="standard",engine="gpu",*,count=2,owners=None,radius=5.,step=1.):
    points = [[-13.,0.,0.],[13.,0.,0.],[0.,1.,0.]]   # third is only for split-owner tests
    cfg = dict(st.BASE,engine=engine,points=points[:count],packets=5000,adaptive=True,
               phantom="case",layout="custom",case_id="ctsynthetic",
               scoring=dict(storage=mode,grid=dict(spacing_mm=[step,1.,1.]),precision=policy.SCHEMA))
    if owners is not None:
        cfg["point_targets"] = owners
    else:
        owners = [0]*count
    g = geometry.make_native([41,3,3],[1.,1.,1.],[0.,0.,0.])
    spec = dosegrid.describe(g,cfg["scoring"]["grid"])
    n = int(np.prod(spec["shape"]))
    rows = []

    def add(role,**kw):
        item = dict(index=len(rows),role=role,grams=1.,state="full",limit=.05,**kw)
        rows.append(SimpleNamespace(meta=item))

    add("target_union",coverage=1.)
    for i,point in enumerate(cfg["points"]):
        add("site",kind="core",center=point,a=i+1,b=None,owner=owners[i],rmax_mm=radius)
    for a,b,mutual in geometry.neighbors(cfg["points"],owners):
        center = np.mean([cfg["points"][a],cfg["points"][b]],axis=0).tolist()
        add("site",kind="midpoint",center=center,a=a+1,b=b+1,owner=owners[a],
            mutual=mutual,rmax_mm=5.)
    ctx = SimpleNamespace(cfg=cfg,g=g,spec=spec,n=n,mode=mode,regions=rows,grams=np.ones(n),
                          group=lambda *args:None,signature=lambda:"synthetic",saved=None)
    if mode=="standard":
        keep = np.zeros(n,dtype=bool)
        online.extend_saved(ctx,keep)
        ctx.saved = np.flatnonzero(keep).astype("<i4")
    ctx.saved_count = n if ctx.saved is None else len(ctx.saved)
    return ctx


def rows(ctx,n=40):
    # Deterministically smooth spatial field and small seed-wise fluctuations.
    gain = (1.+.001*np.sin(np.arange(n*2)))[:,None]
    field = 1.+10.*((np.arange(ctx.n)//9-20.)/13.)**2
    voxel = field if ctx.saved is None else field[ctx.saved]
    return gain*np.ones((1,len(ctx.regions))), gain*voxel


def write_chunk(task,ctx,i,block,seed=None):
    folder = task/"chunks"/f"20261227-000000-{i:08x}"
    folder.mkdir(parents=True)
    st.write(folder/".segment-owner",dict(owner=task.name,kind="chunks",id=folder.name))
    part = st.segment_config(ctx.cfg,i)
    ref = dict(id=folder.name,digests={})
    for arm in st.modes(ctx.cfg):
        history = folder/(arm+".f64")
        proof = folder/(arm+".zip")
        meta = folder/(arm+".json")
        study_job.output(history,block)
        st.write(proof,b"synthetic-test-receipt")
        st.write(meta,dict(seed=seed if seed is not None else part["seed"],inside=[1.,1.],
                          photons=100*st.photons_per_packet(ctx.cfg["points"]),
                          blocks_sha256=st.sha(history),proof_sha256=st.sha(proof)))
        ref["digests"][arm] = st.sha(meta)
    return ref


class Protocol(unittest.TestCase):
    def test_frozen_research_preset(self):
        p = st.read(STUDIO/"lattice_precision_protocol.json")
        self.assertEqual((policy.MIN_EFFECTIVE,policy.MIN_POSITIVE,policy.DRAWS,policy.SEED,
                          policy.STRIDE,policy.REQUIRED,policy.ZERO),
                         tuple(p[k] for k in ("min_effective_segments","min_positive_segments",
                            "draws","seed","stride_segments","stable_checks","near_zero_dose")))
        for k,(pct,absolute) in policy.LIMITS.items():
            r = p["regions"][k]
            self.assertEqual((pct,absolute),(r["precision_pct"],r.get("precision_abs")))
        self.assertIs(online.is_check,st.regional_check)
        self.assertEqual([i for i in range(-10,101) if online.is_check(i,43)],[20,30,40,43])

    def test_tiled_multiplicities_identical_including_uneven_tail(self):
        rng = np.random.default_rng(17303)
        for n,nr in ((86,0),(117,127),(751,169)):
            data = rng.lognormal(0.,1.5,size=(n,nr+1937))
            data[:,::15] = 0.
            draws = policy.Draws(n,77,policy.SEED,[2]*n)
            for cache in (True,False):
                if not cache:
                    draws.cache = None
                original = draws.means(data,scratch=51111)
                tiled = policy._tiled_means(draws,data[:,:nr],data[:,nr:],51111)
                for a,b in zip(original,tiled,strict=True):
                    self.assertEqual(a.tobytes(),b.tobytes())

    def test_request_boundaries(self):
        for mode in ("standard","full"):
            ctx = fixture(mode)
            self.assertEqual(scoring.validate(ctx.cfg,dict(geometry=ctx.g)),ctx.spec)
        for count,size,mode,adaptive,precision in (
            (3900,100,"full",True,policy.SCHEMA),(4050,100,"full",True,policy.SCHEMA),
            (4000,200,"full",True,policy.SCHEMA),(4000,100,"compact",True,policy.SCHEMA),
            (5000,100,"full",False,policy.SCHEMA),(5000,100,"full",True,"regional-v2")):
            cfg = dict(ctx.cfg,packets=count,adaptive=adaptive,
                       scoring=dict(ctx.cfg["scoring"],storage=mode,segment_packets=size,precision=precision))
            with self.subTest(cfg=cfg), self.assertRaises(ValueError):
                scoring.validate(cfg,dict(geometry=ctx.g))
        # No opt-in keeps legacy fixed/compact and adaptive plans available.
        for adaptive in (False,True):
            cfg = dict(ctx.cfg,adaptive=adaptive,packets=700,
                       scoring=dict(grid=ctx.cfg["scoring"]["grid"],storage="compact"))
            scoring.validate(cfg,dict(geometry=ctx.g))
            self.assertEqual(st.segment_plan(cfg),[100]*7)

    def test_first_eligible_stop_and_no_extra(self):
        m = monitor()
        for n in range(1,41):
            push(m)
            r = m.report()
            self.assertEqual(r["streak"],max(0,n//10-1))
            self.assertEqual(r["state"],"warmup" if n<20 else "confirming" if n<40 else "met")
            self.assertEqual(r["effective"],n)
            self.assertEqual(r["next"],20 if n<20 else 30 if n<30 else 40 if n<40 else None)
        with self.assertRaises(ValueError):
            push(m)
        self.assertTrue(m.met)
        json.dumps(r,allow_nan=False)

    def test_entire_streak_resets_on_intermediate_legacy_failure(self):
        m = monitor(budget=55)
        for n in range(1,56):
            push(m,streak=0 if n==35 else 1 if n==36 else 2)
            if n==35:
                self.assertEqual(m.report()["streak"],0)
                self.assertFalse(m.report()["legacy_met"])
            if n==40:
                self.assertEqual(m.report()["streak"],1)
        self.assertTrue(m.met)
        self.assertEqual([r["segments"] for r in m.checks],[20,30,40,50,55])

    def test_drift_restarts_confirmation(self):
        m = monitor()
        push(m)
        item = dict(arm="gpu",metric="valley",id="1–2",direction="Y",value=1.,
                    positive=20,mode="pct",error=.5,guard=.8,goal=3.,status="met")
        m.count = 20
        m._record([item])
        m.count = 30
        m._record([dict(item,value=1.05)])
        self.assertEqual(m.streak,1)
        self.assertEqual(m.report()["worst"]["status"],"drift")
        self.assertFalse(m.met)

    def test_noisy_cpu_blocks_gpu_confirmation(self):
        m = monitor(("gpu","cpu"),budget=43)
        for i in range(43):
            push(m,[STABLE,[20.,1.5,.5+(i%2)*.8,1.5,20.]])
        self.assertFalse(m.met)
        self.assertEqual(m.report()["state"],"budget")
        self.assertEqual(m.report()["worst"]["arm"],"cpu")
        self.assertEqual(m.report()["next"],None)
        self.assertTrue(all(r["remaining"]==0 for r in m.summary if r["arm"]=="gpu"))

    def test_ratio_gate_preserves_correlated_changes(self):
        m = monitor()
        for i in range(20):
            push(m,np.array(STABLE)*(1.+.1*(-1)**i))
        by_kind = {r["metric"]:r["worst"] for r in m.summary}
        self.assertLess(by_kind["pvdr"]["guard"],1e-8)
        self.assertLess(by_kind["pvdr"]["error"],1e-4)
        self.assertGreater(by_kind["peak"]["error"],2.)
        self.assertFalse(m.met)

    def test_near_zero_and_sparse_denominators(self):
        for signal,missing in ((0.,"sparse"),(1.e-6,"denominator")):
            m = monitor()
            for i in range(40):
                push(m,[20.,1.5,signal,1.5,20.])
            r = m.report()
            self.assertFalse(m.met)
            self.assertEqual(r["state"],"insufficient")
            summary = {q["metric"]:q["worst"] for q in m.summary}
            self.assertEqual(summary["pvdr"]["status"],missing)
            self.assertEqual(summary["valley"]["mode"],"abs")
            self.assertEqual(summary["valley"]["goal"],3.e-7)
            json.dumps(r,allow_nan=False)

    def test_nonpositive_or_corrupt_segment_rejected(self):
        for invalid in (np.full((1,1,5),1.),np.full((1,2,5),np.nan),np.full((1,2,5),-1.)):
            m = monitor()
            with self.assertRaises(ValueError):
                m.advance(invalid,2,0)
            self.assertEqual(m.count,0)
        with self.assertRaises(ValueError):
            monitor().advance(np.ones((1,2,5)),2,1)

    def test_memory_cap_cannot_pass(self):
        with patch.object(policy,"MAX_HISTORY",8*5*20):
            m = monitor()
            for i in range(50):
                push(m)
            self.assertFalse(m.met)
            self.assertEqual(m.report()["state"],"insufficient")
            self.assertEqual(m.streak,0)
            self.assertIn("128 MiB",m.report()["reason"])


class Geometry(unittest.TestCase):
    def test_long_or_irregular_paths_fail_before_allocation(self):
        ctx = fixture()
        for cap in (("MAX_TAPS",20),("MAX_METRICS",6)):
            with patch.object(online,*cap),patch.object(online,"_lines",
                            side_effect=AssertionError("must preflight before stencils")):
                keep = np.zeros(ctx.n,dtype=bool)
                online.extend_saved(ctx,keep)
                self.assertFalse(keep.any())
                self.assertIn("内存限制",online._Run(ctx).monitor.issue)

    def test_concave_standard_and_unmodified_legacy_selection(self):
        # Two lobes and a thin remote bridge. The direct chord leaves the
        # structure. A non-integral offset exercises nonzero interpolation taps.
        shape = (141,45,45)
        g = geometry.make_native(list(shape),[1.,1.,1.],[0.,0.,0.])
        target = np.zeros(shape,dtype=bool)
        for center in (30,110):
            target[center-6:center+7,16:29,16:29] = True
            target[center,22:43,22] = True
        target[30:111,42,22] = True
        rho = np.ones(shape)
        cfg = fixture().cfg
        cfg["points"] = [[-40.,.25,.25],[40.,.25,.25]]
        cfg["scoring"].update(margin_mm=0.,grid=dict(spacing_mm="native"))
        original = copy.deepcopy(cfg)
        del original["scoring"]["precision"]
        with tempfile.TemporaryDirectory(dir=STUDIO/"tests") as tmp:
            case = Path(tmp)
            st.write(case/"case.json",dict(geometry=g))
            with patch.object(study_regions.measure,"checked_case",return_value=case), \
                    patch.object(study_regions.measure,"geometry",return_value=(rho,target,g)), \
                    patch.object(study_regions.measure,"Density",return_value=rho):
                with patch.dict(sys.modules,{"lattice_precision_online":None,
                                             "lattice_precision_monitor":None}):
                    old = study_regions.Context(case,original)
                    signature = old.signature()
                active = study_regions.Context(case,cfg)
                duplicate = study_regions.Context(case,original)
                self.assertEqual(signature,duplicate.signature())
            self.assertTrue(np.array_equal(duplicate.saved,old.saved))
            expected = target.ravel().copy()
            for region in old.regions:
                if region.meta["role"]=="site":
                    expected[region.ids] = True
            self.assertTrue(np.array_equal(old.saved,np.flatnonzero(expected)))
            raw = online._Run(active)
            self.assertFalse(raw.monitor.issue)
            support = active.saved[raw.cells]
            self.assertGreater(len(np.setdiff1d(support,old.saved)),0)
            self.assertTrue(np.array_equal(active.saved,np.union1d(old.saved,support)))
            self.assertEqual(active.cost["stored_cells"],active.saved_count)
            self.assertTrue(np.array_equal(old.grams,active.grams))
            self.assertEqual([r.meta for r in old.regions],[r.meta for r in active.regions])

    def test_absent_or_unresolvable_pairs(self):
        for ctx in (fixture(count=1),fixture(count=2,owners=[0,1]),
                    fixture(count=3,owners=[0,0,1]),fixture(radius=13.),fixture(step=41.)):
            run = online._Run(ctx)
            self.assertIsNotNone(run.monitor.issue)
            for i in range(50):
                run.read({}, {},dict(packets=100*(i+1),streak=2,remaining=0))
            self.assertEqual(run.regional()["state"],"insufficient")
            self.assertEqual(run.regional()["effective"],0)
            self.assertEqual(run.regional()["received"],50)
            self.assertIsNone(run.regional()["history_sha256"])
            self.assertFalse(run.monitor.met)

    def test_only_required_oar_and_targets_must_be_complete(self):
        ctx = fixture()
        organ = dict(index=len(ctx.regions),role="OAR",owner=2,state="partial",coverage=.9,
                     grams=.8,limit=None)
        ctx.regions.append(SimpleNamespace(meta=organ))
        self.assertIsNone(online._Run(ctx).monitor.issue)
        organ["limit"] = .01
        self.assertIsNotNone(online._Run(ctx).monitor.issue)
        organ.update(coverage=1.,state="full")
        self.assertIn("organ",[r["metric"] for r in online._Run(ctx).monitor.info["regions"]])
        ctx.regions[0].meta["coverage"] = .99
        self.assertIsNotNone(online._Run(ctx).monitor.issue)

    def test_standard_keeps_all_positive_weight_cells(self):
        a,b = fixture(),fixture("full")
        self.assertLess(a.saved_count,a.n)
        self.assertGreater(a.saved_count,2)
        ra,rb = online._Run(a),online._Run(b)
        self.assertTrue(np.array_equal(a.saved[ra.cells],rb.cells))
        self.assertTrue(np.array_equal(ra.monitor.grid["weights"],rb.monitor.grid["weights"]))
        a.saved = a.saved[1:]
        self.assertIn("没有覆盖",online._Run(a).monitor.issue)


class Integration(unittest.TestCase):
    def test_incremental_rse_reproduces_all_legacy_outputs(self):
        ctx = fixture("full","pair")
        ctx.regions[0].meta["limit"] = .0002
        ctx.regions[1].meta["state"] = "partial"
        ctx.regions[2].meta["limit"] = None
        ctx.group = lambda k:ctx.regions[1 if k=="core" else 3]
        rng = np.random.default_rng(1729)
        signals = {k:rng.lognormal(.1,.03,size=(100,len(ctx.regions))) for k in ("gpu","cpu")}
        signals["cpu"][:,3] = 0.
        live = LiveRSE(ctx)
        prior = dict(segments=0)
        for n in range(1,51):
            current = {k:v[:2*n] for k,v in signals.items()}
            digests = {k:hashlib.sha256(v).hexdigest() for k,v in current.items()}
            actual = live.extend(ctx,current,n,prior,digests)
            self.assertEqual(actual,online._legacy(ctx,current,n))
            prior = actual

    def test_signal_prefix_and_live_cache_tamper(self):
        ctx = fixture()
        for fault in ("prefix","moments","history","checksum"):
            s = rows(ctx,2)[0]
            live = LiveRSE(ctx)
            old = live.extend(ctx,{"gpu":s[:2]},1,dict(segments=0))
            proof = None
            if fault=="prefix":
                s[0,1] += 1.
            elif fault=="moments":
                live.m2[0,1] += 1.
            elif fault=="history":
                old = copy.deepcopy(old)
                old["checks"][-1]["streak"] = 1
            else:
                proof = dict(gpu="0"*64)
            with self.subTest(fault=fault),self.assertRaises(ValueError):
                live.extend(ctx,{"gpu":s},2,old,proof)

    def test_geometry_totals_and_segment_cache_tamper(self):
        for fault in ("weights","total","history"):
            ctx = fixture()
            s,b = rows(ctx,n=1)
            run = online._Run(ctx)
            run.read({"gpu":s},{"gpu":b},dict(packets=100,streak=0,remaining=1))
            if fault=="weights":
                run.monitor.grid["weights"][0,0] += .02
            elif fault=="total":
                run.monitor.totals[0,1] += .02
            else:
                run.monitor.raw[0,0,-1] += .02
            with self.subTest(fault=fault),self.assertRaises(ValueError):
                run.validate_cache(deep=True)

    def test_estimate_limits_and_crossing(self):
        ctx = fixture()
        initial = online.estimate(ctx)
        first = initial["regions"]+initial["cells"]
        self.assertTrue(initial["supported"])
        self.assertEqual(initial["history_bytes"],8*50*first)
        self.assertGreater(initial["working_bytes"],initial["history_bytes"])
        self.assertFalse(online.estimate(fixture(count=1))["supported"])
        with patch.object(policy,"MAX_HISTORY",8*first*49):
            run = online._Run(ctx)
            self.assertIn("49",run.resource["warning"])
            s,b = rows(ctx,n=50)
            for i in range(50):
                run.read({"gpu":s},{"gpu":b[2*i:2*i+2]},dict(packets=100*(i+1),
                         streak=0,remaining=1))
            self.assertEqual(run.regional()["effective"],49)
            self.assertEqual(run.regional()["received"],50)
            self.assertFalse(run.monitor.met)
            self.assertEqual(run.monitor.raw.nbytes,0)
        with patch.object(policy,"MAX_HISTORY",8*first*39):
            q = online.estimate(ctx)
            self.assertFalse(q["supported"])
            self.assertIn("128 MiB",q["reason"])

    def test_legacy_checkpoint_has_no_import_or_new_keys(self):
        ctx = fixture("full")
        del ctx.cfg["scoring"]["precision"]
        with tempfile.TemporaryDirectory(dir=STUDIO/"tests") as tmp:
            work = Path(tmp)
            (work/"gpu").mkdir()
            signals = rows(ctx,n=7)[0]
            study_job.output(work/"gpu"/study_job.SIGNALS,signals)
            study_job.output(work/"gpu"/study_job.ENERGY,np.ones(ctx.n))
            digests = study_job.checkpoint_data(work,ctx,7)[1]
            old = study_measure.status(ctx,{"gpu":signals},7)
            old.update(digests=digests,schema=study_job.SCHEMA,signature=ctx.signature())
            st.write(work/"checkpoint.json",old)
            with patch.dict(sys.modules,{"lattice_precision_online":None,
                                         "lattice_precision_monitor":None}):
                self.assertEqual(study_job._checkpoint_status(work,ctx),old)
            self.assertTrue(old["met"])
            self.assertNotIn("regional",old)

    def test_live_resume_published_and_legacy_replay(self):
        for mode,engine in (("standard","gpu"),("full","pair")):
            with self.subTest(mode=mode), tempfile.TemporaryDirectory(dir=STUDIO/"tests") as tmp:
                ctx = fixture(mode,engine)
                task = Path(tmp)/"20261227-000000-00000001"
                work = task/"checkpoints"/"current"
                work.mkdir(parents=True)
                signals,blocks = rows(ctx)
                prior = dict(segments=0,chunks=[])
                arms = st.modes(ctx.cfg)
                for i in range(40):
                    ref = write_chunk(task,ctx,i,blocks[2*i:2*i+2])
                    actual = {arm:signals[:2*i+2] for arm in arms}
                    if i==21:
                        bad = copy.deepcopy(prior)
                        bad["regional"]["streak"] = 0
                        with self.assertRaisesRegex(ValueError,"前一分区精度检查点"):
                            online.status(ctx,actual,i+1,work=work,prior=bad,ref=ref)
                    digests = {k:{study_job.SIGNALS:hashlib.sha256(v).hexdigest()}
                               for k,v in actual.items()}
                    status = online.status(ctx,actual,i+1,work=work,prior=prior,ref=ref,
                                           digests=digests)
                    prior = dict(status,chunks=[*prior["chunks"],ref])
                    self.assertEqual(status["met"],i==39)
                    if i==6:
                        self.assertTrue(status["regional"]["legacy_met"])
                        legacy = study_measure.status(ctx,actual,i+1)
                        self.assertEqual(legacy,dict({k:status[k] for k in legacy},met=True))
                    if i==22:
                        ctx = fixture(mode,engine)  # lost all live monitor state
                self.assertEqual(status["streak"],35)
                self.assertEqual(status["regional"]["streak"],3)
                self.assertEqual(status["regional"]["state"],"met")
                for arm in arms:
                    (work/arm).mkdir()
                    (task/arm).mkdir()
                    study_job.output(work/arm/study_job.SIGNALS,signals)
                    study_job.output(work/arm/study_job.ENERGY,np.ones(ctx.n))
                    study_job.output(task/arm/study_job.BLOCKS,blocks)
                digests = study_job.checkpoint_data(work,ctx,40)[1]
                prior.update(digests=digests,schema=study_job.SCHEMA,signature=ctx.signature(),
                             live_limits=study_job.live_limits(ctx))
                st.write(work/"checkpoint.json",prior)
                with patch.object(policy.Monitor,"_measure",side_effect=AssertionError("warm")):
                    self.assertEqual(study_job._checkpoint_status(work,ctx),prior)
                rebuilt = fixture(mode,engine)
                observe = policy.Monitor._measure
                with patch.object(policy.Monitor,"_measure",autospec=True,side_effect=observe) as fn:
                    self.assertEqual(study_job.verify_checkpoint(work,rebuilt),prior)
                    self.assertEqual(fn.call_count,3)
                    self.assertEqual(online.status(rebuilt,actual,40,root=task),status)
                    self.assertEqual(fn.call_count,6)
                # Even a single altered retained history entry fails recovery.
                history = task/"chunks"/prior["chunks"][3]["id"]/"gpu.f64"
                if mode=="full":
                    # The first cell lies outside all monitored lines. The
                    # independent full-file proof still has to reject it.
                    with history.open("r+b") as f:
                        f.write(np.array([7.],dtype="<f8").tobytes())
                    with self.assertRaises(ValueError):
                        study_job.verify_checkpoint(work,ctx)
                with history.open("r+b") as f:
                    f.seek(8*int(ctx._regional_run.cells[0]))
                    f.write(np.array([7.],dtype="<f8").tobytes())
                with self.assertRaisesRegex(ValueError,"原始分区精度历史"):
                    study_job._checkpoint_status(work,ctx)
                with self.assertRaises(ValueError):
                    study_job.verify_checkpoint(work,fixture(mode,engine))

    def test_incomplete_history_cannot_be_used(self):
        with tempfile.TemporaryDirectory(dir=STUDIO/"tests") as tmp:
            ctx = fixture()
            task = Path(tmp)/"20261227-000000-00000002"
            work = task/"checkpoints"/"current"
            work.mkdir(parents=True)
            signals,blocks = rows(ctx,n=2)
            prior = dict(segments=0,chunks=[])
            ref = write_chunk(task,ctx,0,blocks[:2],seed=st.segment_config(ctx.cfg,1)["seed"])
            with self.assertRaisesRegex(ValueError,"独立段种子"):
                online.status(ctx,{"gpu":signals[:2]},1,work=work,prior=prior,ref=ref)
            with self.assertRaisesRegex(ValueError,"分段数量或顺序"):
                online.status(ctx,{"gpu":signals},2,work=work,stored=dict(chunks=[ref,ref],segments=2))


if __name__=="__main__":
    unittest.main()
