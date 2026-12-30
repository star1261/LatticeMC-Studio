"""Queue protocol tests. The worker is simulated here, real runs use integration_queue."""
from __future__ import annotations

from pathlib import Path
import sys
import shutil
import tempfile
import unittest
from unittest.mock import patch

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent),str(HERE)]
import experiment_plan as plan
import experiment_queue as queue
import experiment_summary as summary
import integration_layout as layout
import longjob
import records
import server
import settings as st
import workbench


def spec(cfg):
    p=cfg["plan"]
    ref=dict(case_id=p["case_id"],id=p["id"],revision=p["revision"],sha256=cfg["plan_sha256"])
    return dict(name="分段对照",plans=[ref],grids=[dict(spacing_mm="native")],packets=[200],
                seeds=[19,23],flights=["standard"],engine="cpu",threads=4,storage="standard",
                save_grid=False,segment_packets=100,adaptive=False,margin_mm=10)


class ExperimentTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temp=tempfile.TemporaryDirectory()
        cls.addClassCleanup(cls.temp.cleanup)
        cls.root=records.initialize(Path(cls.temp.name))
        case,cfg=layout.prepare(cls.root,"lattice",4)
        cls.spec=spec(cfg)

    def setUp(self):
        # Per-test registries, since tasks are now found across experiments.
        scratch=tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.root=Path(scratch.name)
        shutil.copytree(type(self).root,self.root,dirs_exist_ok=True)
        self.app=workbench.Studio(self.root)
        self.app.environment["state"]="ready"
        self.calls=[]

    def test_physical_sample_schedule(self):
        q = dict(self.spec, seeds=[17,29,31,37,41,43,47], budget=dict(basis="all_seeds", photons=[100_000_000]))
        del q["packets"]
        self.assertEqual(plan.inputs(q), 7)
        for n, actual in ((7, 102312000), (10, 100800000)):
            schedule = plan.sample_table(q, st.photons_per_packet([None]*n))[0]
            self.assertEqual(schedule["packets"], 1500)
            self.assertEqual(schedule["all_seeds"], actual)
            self.assertEqual(schedule["per_seed"]*7, actual)
        q["budget"]["basis"] = "per_seed"
        schedule = plan.sample_table(q, 9600)[0]
        self.assertEqual(schedule["packets"], 10450)
        self.assertEqual(schedule["per_seed"], 100320000)
        self.assertEqual(schedule["all_seeds"], 702240000)
        q["adaptive"] = True
        self.assertEqual(plan.sample_table(q, 9600)[0]["packets"], 10500)
        q["budget"]["photons"] = [10]
        self.assertEqual(plan.sample_table(q, 9600)[0]["packets"], 700)

    def test_csv_order_stable_after_json_round_trip(self):
        row = dict(photons=14400000, job="a", role="GTV", wall_s=3., z_extra=4, a_extra=5)
        original = summary.csv_bytes([row])
        self.assertEqual(original, summary.csv_bytes([dict(sorted(row.items()))]))
        self.assertEqual(original.decode("utf-8-sig").splitlines()[0],
                         "job,photons,wall_s,role,a_extra,z_extra")

    def test_budget_rejects_invalid_or_colliding_sizes(self):
        q = dict(self.spec)
        del q["packets"]
        for value in ([0], [True], [1.1], [1,1], [], [2**54]):
            with self.subTest(n=value), self.assertRaises(ValueError):
                plan.inputs(dict(q, budget=dict(photons=value, basis="per_seed")))
        for value in ([1,2], [10**14]):
            with self.assertRaises(ValueError):
                plan.sample_table(dict(q, budget=dict(photons=value, basis="all_seeds")), 9600)
        with self.assertRaises(ValueError):
            plan.inputs(dict(self.spec,budget=dict(photons=[10],basis="all_seeds")))

    def test_photons_frozen_and_counted_independently(self):
        q = dict(self.spec, budget=dict(basis="all_seeds", photons=[3_840_000, 7_680_000]),engine="pair")
        del q["packets"]
        batch,preview = plan.prepare(self.app,q)
        self.assertEqual([r["packets"] for r in batch["tasks"]], [200,200,400,400])
        self.assertEqual(preview["cost"]["photons"], 2*(3_840_000+7_680_000))
        key = plan.create(self.app,q,preview["digest"])
        frozen,_ = plan.read(self.app,key)
        for r in frozen["tasks"]:
            cfg = plan.cfg_for(frozen,r)
            self.assertEqual(st.photons_per_packet(cfg["points"])*cfg["packets"]*2, r["requested_photons"])

    def register(self,changes=None):
        q=dict(self.spec,**(changes or {}))
        preview=server.change(self.app,"experiments",dict(action="preview",spec=q))
        key=queue.action(self.app,dict(action="register",spec=q,digest=preview["digest"]))["id"]
        return key,plan.read(self.app,key)[0]

    @staticmethod
    def snapshot(path):
        return dict(config=st.read(path/"request.json"),locations=[],change_pct=None,
                    devices=dict(cpu=dict(met=None,blocks=4,photons=1920000)))

    def finish(self,path):
        self.calls.append(path.name)
        st.write(path/records.RECEIPT,dict(id=path.name))
        self.app._terminal(path,"complete","模拟完成")

    def simulate(self,key,worker=None):
        def report(root,batch,state,rows):
            self.assertEqual([r["job"] for r in rows],[r["job"] for r in batch["tasks"]])
            return {}
        with patch.object(self.app,"_work",worker or self.finish), \
             patch("records.verify",lambda path,cases:self.snapshot(path)), \
             patch("experiment_summary.extract",lambda job,*args:dict(job=job.name)), \
             patch("experiment_summary.write",report):
            self.app.experiments.start(key)
            self.app.worker.join(30)
            self.assertFalse(self.app.worker.is_alive())
        return self.app.experiments.detail(key)

    def test_duplicate_and_partly_reused_designs(self):
        key,first=self.register()
        self.assertEqual(self.register()[0],key)
        self.assertEqual(len(self.app.experiments.catalog()),1)
        cfg=plan.cfg_for(first,first["tasks"][0])
        with self.assertRaisesRegex(ValueError,"先完成原实验"):
            self.app.run(cfg)
        other,next_batch=self.register(dict(name="跨实验",seeds=[19,31]))
        self.assertNotEqual(key,other)
        self.assertEqual(next_batch["cost"]["referenced"],1)
        self.assertEqual(next_batch["cost"]["waiting"],1)
        self.assertEqual(next_batch["cost"]["photons"],200*9600)
        self.assertEqual(next_batch["tasks"][0]["job"],first["tasks"][0]["job"])
        self.assertEqual(self.simulate(other)["state"],"error")
        self.assertEqual(self.calls,[])
        self.assertEqual(self.simulate(key)["state"],"complete")
        borrowed=self.app.results/self.calls[0]
        before={p.name:p.read_bytes() for p in borrowed.iterdir() if p.is_file()}
        with patch("records.verify",lambda path,cases:self.snapshot(path)):
            self.assertEqual(self.app.run(cfg),borrowed.name)
        self.assertEqual(self.simulate(other)["state"],"complete")
        self.assertEqual(len(self.calls),3)
        self.assertEqual(before,{p.name:p.read_bytes() for p in borrowed.iterdir() if p.is_file()})
        final,reused=self.register(dict(name="零新增"))
        self.assertEqual(reused["cost"]["photons"],0)
        self.assertEqual(reused["cost"]["waiting"],0)
        self.assertEqual(self.simulate(final)["state"],"complete")
        self.assertEqual(len(self.calls),3)

    def test_batch_borrows_running_standalone_then_rechecks_receipt(self):
        # Hold the normal single-job launch right after _begin took ownership.
        design,before=plan.prepare(self.app,self.spec)
        cfg=plan.cfg_for(design,design["tasks"][0])
        with patch("workbench.threading.Thread.start"):
            running=self.app.run(cfg)
        self.assertEqual(self.app.active["id"],running)
        self.assertEqual(self.app.history,[])
        with self.assertRaisesRegex(ValueError,"预览后输入改变"):
            plan.create(self.app,self.spec,before["digest"])
        key,batch=self.register()
        first,second=batch["tasks"]
        self.assertEqual(first["job"],running)
        self.assertIsNone(first["reuse"]["owner"])
        self.assertIsNone(first["reuse"]["receipt"])
        self.assertNotIn("reuse",second)
        self.assertEqual(batch["cost"]["waiting"],1)
        self.assertEqual(batch["cost"]["photons"],200*9600)
        path=self.app.results/running
        self.assertFalse((path/"experiment.json").exists())
        self.finish(path)
        self.assertEqual(self.simulate(key)["state"],"complete")
        self.assertEqual(self.calls,[running,second["job"]])
        self.assertFalse((path/"experiment.json").exists())

    def test_batch_waits_for_its_borrowed_standalone_after_pause(self):
        design,_=plan.prepare(self.app,self.spec)
        cfg=plan.cfg_for(design,design["tasks"][0])
        with patch("workbench.threading.Thread.start"):
            running=self.app.run(cfg)
        key,_=self.register(dict(seeds=[cfg["seed"]]))
        path=self.app.results/running
        self.app._terminal(path,"paused","已暂停")
        state=(path/records.HISTORY).read_bytes()
        self.assertEqual(self.simulate(key)["state"],"error")
        self.assertEqual(self.calls,[])
        self.assertEqual((path/records.HISTORY).read_bytes(),state)

    def test_lost_borrowed_job_never_recomputes(self):
        key,batch=self.register()
        self.assertEqual(self.simulate(key)["state"],"complete")
        other,b=self.register(dict(name="归档被改"))
        old=self.app.results/b["tasks"][0]["job"]
        stored=(old/records.HISTORY).read_bytes()
        (old/records.RECEIPT).write_bytes(b"changed")
        self.assertEqual(self.simulate(other)["state"],"error")
        self.assertEqual(len(self.calls),2)
        self.assertEqual((old/records.HISTORY).read_bytes(),stored)

    def test_matching_requires_same_source_and_computation(self):
        key,data=self.register()
        cfg=plan.cfg_for(data,data["tasks"][0])
        import experiment_reuse
        version=records.provenance()
        self.assertTrue(experiment_reuse.find(self.app,{plan.digest(cfg):cfg},version))
        version["components"]["ui/labels.js"]="display-only"
        self.assertTrue(experiment_reuse.find(self.app,{plan.digest(cfg):cfg},version))
        version["components"]["transport.py"]="changed"
        self.assertFalse(experiment_reuse.find(self.app,{plan.digest(cfg):cfg},version))
        for q in (dict(cfg,seed=cfg["seed"]+1),dict(cfg,save_grid=True),dict(cfg,packets=350)):
            self.assertFalse(experiment_reuse.find(self.app,{plan.digest(q):q},records.provenance()))

    def test_matrix(self):
        q=dict(self.spec,engine="pair",flights=["standard","woodcock"],
               grids=[dict(spacing_mm="native"),layout.BOX],packets=[150,200])
        batch,view=plan.prepare(self.app,q)
        self.assertEqual(len(batch["tasks"]),16)
        self.assertEqual(view["cost"]["photons"],16*175*9600*2)
        self.assertEqual(sum(u["output_bytes"] for u in batch["tasks"]),view["cost"]["output_bytes"])
        self.assertTrue(any(c["state"]!="full" for c in view["templates"][-1]["coverage"]))
        self.assertTrue(all(t["stored_cells"]>0 for t in view["templates"]))
        for bad in [dict(seeds=[1,1]),dict(seeds=[1,1+st.SEGMENT_STRIDE]),
                    dict(packets=[100,150,100]),dict(grids=[q["grids"][0],dict(spacing_mm=[6,8,10])]),
                    dict(engine="cpu"),dict(plans=q["plans"]*2),dict(threads=True),dict(seeds=[0]),
                    dict(storage="other"),dict(segment_packets=22),dict(margin_mm=-1),dict(packets=[150],adaptive=True)]:
            with self.assertRaises(ValueError,msg=str(bad)):
                plan.prepare(self.app,dict(q,**bad))
        with self.assertRaises(ValueError):plan.create(self.app,dict(q,seeds=[91]),view["digest"])
        with self.assertRaises(ValueError):queue.action(self.app,dict(action="start",id="../../"))
        with self.assertRaises(ValueError):queue.action(self.app,dict(action="list",unwanted=True))

    def test_regional_freeze_and_incompatible_budgets(self):
        q=dict(self.spec,packets=[4000,4100],adaptive=True,precision="regional-v1",
               flights=["grouped"],engine="gpu")
        batch,view=plan.prepare(self.app,q)
        self.assertEqual(len(batch["tasks"]),4)
        self.assertIn("regional",view["templates"][0])
        for task in batch["tasks"]:
            cfg=plan.cfg_for(batch,task)
            self.assertTrue(st.regional_precision(cfg))
            self.assertEqual(st.ct_acceleration(cfg),"fast-grouped")
            self.assertEqual(st.segment_plan(cfg),[100]*(cfg["packets"]//100))
            part=st.segment_config(cfg,len(st.segment_plan(cfg))-1)
            self.assertFalse(st.regional_precision(part))
            self.assertEqual(st.validated(part,self.app.cases,segment=True),part)
        for bad in (dict(packets=[4000,3900]),dict(segment_packets=200),dict(storage="compact"),
                    dict(adaptive=False),dict(precision="v2"),dict(precision=None)):
            with self.assertRaises(ValueError,msg=str(bad)):plan.prepare(self.app,dict(q,**bad))
        target=dict(q,budget=dict(basis="all_seeds",photons=[10_000_000]))
        del target["packets"]
        with self.assertRaises(ValueError):plan.prepare(self.app,target)

    def test_flight_capabilities_and_invalid_combinations(self):
        caps=queue.action(self.app,dict(action="list"))["flight_capabilities"]
        self.assertEqual(caps,self.app.snapshot()["flight_capabilities"])
        self.assertEqual(set(caps["labels"]),{"standard","woodcock","walk","hybrid","grouped"})
        self.assertEqual(set(caps["fixed_gpu"]),{"walk","hybrid","grouped"})
        self.assertEqual(caps["segment_packets"],100)
        q=dict(self.spec,engine="gpu",packets=[700])
        for mode in caps["fixed_gpu"]:
            for change in (dict(engine="cpu"),dict(engine="pair"),dict(adaptive=True),
                           dict(segment_packets=200),dict(segment_packets=100.0)):
                bad=dict(q,flights=["standard",mode],**change)
                with self.subTest(mode=mode,change=change),patch("layout_api.context") as context:
                    with self.assertRaises(ValueError):plan.prepare(self.app,bad)
                    context.assert_not_called()
        for invalid in ("fast","fast-hybrid","fast-grouped","combined","pool",None,[]):
            with self.subTest(invalid=invalid),self.assertRaises(ValueError):
                plan.inputs(dict(q,flights=[invalid]))
        with self.assertRaises(ValueError):plan.inputs(dict(q,engine="cpu",flights=["woodcock"]))
        # Standard and Woodcock still allow paired, adaptive and larger segments.
        original=dict(q,engine="pair",adaptive=True,flights=["standard","woodcock"],segment_packets=200)
        batch,_=plan.prepare(self.app,original)
        for row in batch["tasks"]:
            cfg=plan.cfg_for(batch,row)
            self.assertIs(workbench.desktop_driver(cfg),workbench.launch)
            self.assertEqual(st.flight(cfg),row["flight"])

    def test_frozen_modes_reach_resident_driver_and_resume(self):
        drivers={"standard":"fast","woodcock":"fast-major","walk":"fast-walk",
                 "hybrid":"fast-hybrid","grouped":"fast-grouped"}
        def history():
            return {p:st.sha(p) for p in (self.root/"plans").rglob("*.json")}
        before=history()
        self.assertTrue(before)
        key,batch=self.register(dict(engine="gpu",flights=list(drivers),seeds=[19],packets=[250]))
        design=plan.folder(self.app,key)/"design.json"
        frozen=design.read_bytes()
        rows=batch["tasks"]
        self.assertEqual(len({row["digest"] for row in rows}),len(drivers))
        self.assertEqual(batch["cost"]["photons"],250*9600*len(drivers))
        for row in rows:
            cfg=plan.cfg_for(batch,row)
            # These two legacy requests must keep their original byte encoding.
            if row["flight"] in ("standard","woodcock"):
                old=dict(batch["templates"][0]["cfg"],seed=19,packets=250)
                if row["flight"]=="woodcock":old["flight"]="woodcock"
                self.assertEqual(st.canonical(cfg),st.canonical(old))
                self.assertEqual(plan.digest(old),row["digest"])
            self.assertEqual(st.segment_plan(cfg),[100,150])
            for idx in (0,1):
                part=st.segment_config(cfg,idx)
                self.assertEqual(st.validated(part,self.app.cases,segment=True),part)
                self.assertEqual(st.flight(part),row["flight"])
                if row["flight"] in st.RESIDENT_FLIGHTS:
                    with self.assertRaises(ValueError):
                        st.validated(dict(part,packets=200),self.app.cases,segment=True)
        for changed in ("hybrid","pool",None):
            with self.assertRaises(ValueError):plan.cfg_for(batch,dict(rows[-1],flight=changed))

        # Keep the real queue, Studio worker and longjob driver selection. Stop
        # immediately before transport, recording which session was selected.
        starts=[]
        def capture(path,cases,cfg,launch,progress,update,*,resident=False):
            self.assertTrue(resident)
            self.assertEqual(cfg,st.read(path/"request.json"))
            self.assertEqual(st.sha(path/"request.json"),st.read(path/"experiment.json")["digest"])
            starts.append((st.flight(cfg),launch.driver_mode))
            if len(starts)==5:raise longjob.Paused()
            st.write(path/records.RECEIPT,dict(id=path.name))
            return "模拟完成"
        with patch("experiment_resources.device_memory",return_value={}), \
             patch("workbench.subprocess.Popen",side_effect=AssertionError("禁止启动外部进程")), \
             patch("longjob._execute",capture):
            first=self.simulate(key,self.app._work)
            self.assertEqual((first["state"],first["done"]),("paused",4),first["detail"])
            final=self.simulate(key,self.app._work)
            self.assertEqual((final["state"],final["done"]),("complete",5),final["detail"])
        expected=[(mode,"--session-"+driver) for mode,driver in drivers.items()]
        self.assertEqual(starts,expected+[expected[-1]])
        self.assertEqual([t["flight"] for t in final["tasks"]],list(drivers))
        self.assertEqual(design.read_bytes(),frozen)
        self.assertEqual(history(),before)

    @staticmethod
    def grouped_log(*,sms=36,name="Test GPU",low=4):
        import optical_integral_test
        log=optical_integral_test.OpticalLog.log()
        log=log.replace("sms=36",f"sms={sms}").replace("low_resident=4",f"low_resident={low}")
        log=log.replace("low_blocks=144",f"low_blocks={low*sms}").replace("high_blocks=108",f"high_blocks={3*sms}")
        return f"active_device={name}\n"+log

    def add_group(self,job,cfg,log,*,saved_log=None):
        """Keep real HEAD, metadata, ZIP, log parser and add/commit guards."""
        from types import SimpleNamespace
        import time
        import study_job as study
        previous,head=longjob._load(job,cfg)
        number=len(head["trend"])+1
        segment=longjob._fresh(job,"staging")
        part=st.segment_config(cfg,number-1)
        st.write(segment/"request.json",part)
        (segment/"gpu").mkdir()
        st.write(segment/"gpu"/"run.log",(saved_log or log).encode())
        ctx=SimpleNamespace(cfg=cfg,signature=lambda:"grid",case=None,g=None,
                            geometry_check=None,regions=[],saved_count=0)
        info=dict(pool_trial="fast-grouped",device=log.splitlines()[0].split("=",1)[1],
                  flight=study.measure.photon_flight(cfg,log))
        def save(ctx,part,arm,folder,info,previous,current,chunk):
            study.save_proof(folder,chunk/"gpu.zip")
            st.write(chunk/"gpu.f64",b"")
            st.write(chunk/"gpu.json",dict(device=info["device"],seed=part["seed"],
                pool_trial=info["pool_trial"],inside=[0.]*(part["packets"]//50),
                proof_sha256=st.sha(chunk/"gpu.zip"),blocks_sha256=st.sha(chunk/"gpu.f64")))
        status=dict.fromkeys(longjob.FIELDS,None)
        status.update(packets=100*number,photons=100*number*st.photons_per_packet(cfg["points"]),segments=number)
        work=longjob._fresh(job,"checkpoints")
        with patch.object(study,"checkpoint_data",return_value=(None,{})), \
             patch.object(study.measure,"execution",return_value=info), \
             patch.object(study.paired,"verify_sources"),patch.object(study,"append_arm",save), \
             patch.object(study,"_ordinary_status",return_value=status):
            stored=study.add(work,ctx,segment,previous,pool_trial="fast-grouped")
        longjob._commit(job,work,stored,head,time.monotonic(),{})
        return work,stored,ctx

    def paused_group(self,*,batch=False,uid=""):
        key,design=self.register(dict(engine="gpu",flights=["grouped"],seeds=[19]))
        first=design["tasks"][0]
        cfg=plan.cfg_for(design,first)
        job=(plan.ensure_ready(self.app,design,first)[0] if batch else
             records.request(self.app.results,self.app.cases,cfg))
        with patch.dict("os.environ",{"LATTICEMC_GPU_UUID":uid}):
            self.add_group(job,cfg,self.grouped_log())
        st.write(job/"pause.request",b"pause")
        status=records.terminal(records.initial(job),"paused","已暂停。")
        records.persist(job,status)
        self.app.history.insert(0,status)
        self.app.environment.update(gpu=True,device=dict(name="Test GPU",sms=36))
        return key,job,cfg

    def test_grouped_legacy_device_preflight_and_tamper(self):
        _,job,cfg=self.paused_group()
        head=(job/longjob.HEAD).read_bytes()
        env=self.app.environment
        self.assertEqual(longjob.restore_live(job,cfg,environment=env)["segments"],1)
        with patch.object(self.app,"_begin") as begin:
            for changed in (dict(name="Test GPU",sms=60),dict(name="Other",sms=36),{}):
                env["device"]=changed
                with self.assertRaisesRegex(ValueError,"原显卡"):
                    self.app.resume(job.name)
            begin.assert_not_called()
        self.assertIsNone(self.app.active)
        self.assertEqual((job/longjob.HEAD).read_bytes(),head)
        self.assertTrue((job/"pause.request").is_file())
        self.assertEqual(longjob.restore_live(job,cfg)["packets"],100)
        next((job/"chunks").glob("*/gpu.zip")).write_bytes(b"bad")
        with self.assertRaisesRegex(ValueError,"凭据已改变"):
            longjob.restore_live(job,cfg,environment=env)

    def test_grouped_uuid_pinned_and_batch_preflight(self):
        key,job,cfg=self.paused_group(batch=True,uid="GPU-original")
        with patch.dict("os.environ",{"LATTICEMC_GPU_UUID":"GPU-original"}):
            self.assertEqual(longjob.restore_live(job,cfg,environment=self.app.environment)["segments"],1)
        with patch.dict("os.environ",{"LATTICEMC_GPU_UUID":"GPU-other"}):
            result=self.simulate(key)
        self.assertEqual(result["state"],"error")
        self.assertIn("原显卡",result["detail"])
        self.assertEqual(result["tasks"][0]["attempts"],[])
        self.assertTrue((job/"pause.request").is_file())
        self.assertFalse(self.calls)

    def test_grouped_incompatible_segment_never_commits(self):
        import study_job as study
        _,job,cfg=self.paused_group()
        head=(job/longjob.HEAD).read_bytes()
        for changed in (self.grouped_log(sms=60),self.grouped_log(name="Other"),
                        self.grouped_log(low=3),self.grouped_log().replace(
                        "optical_policy=1","optical_policy=2 max_pitch_um=3000")):
            with self.assertRaisesRegex(ValueError,"未提交本段"):
                self.add_group(job,cfg,changed)
            self.assertEqual((job/longjob.HEAD).read_bytes(),head)
        with self.assertRaisesRegex(ValueError,"保存期间"):
            self.add_group(job,cfg,self.grouped_log(),saved_log=self.grouped_log(sms=60))
        self.assertEqual((job/longjob.HEAD).read_bytes(),head)
        with patch.dict("os.environ",{"LATTICEMC_GPU_UUID":"GPU-original"}):
            work,status,ctx=self.add_group(job,cfg,self.grouped_log())
        self.assertEqual(status["segments"],2)
        self.assertNotIn("GPU-original",(work/"checkpoint.json").read_text("utf8"))
        with patch.object(study,"_checkpoint_status",return_value=status):
            self.assertEqual(study.verify_checkpoint(work,ctx),status)
        # No more transport is needed to retry a failed publication.
        env=dict(gpu=True,device=dict(name="Other",sms=60))
        self.assertEqual(longjob.restore_live(job,cfg,environment=env)["segments"],2)

    def test_grouped_mixed_legacy_history_stops_before_transport(self):
        import study_job as study
        _,job,cfg=self.paused_group()
        log=self.grouped_log(sms=60)
        # Simulate a previously accepted second segment with all hashes intact.
        layout=study._group_layout("Test GPU",study.measure.photon_flight(cfg,log))
        with patch.object(study,"_first_group",return_value=layout):
            work,status,ctx=self.add_group(job,cfg,log)
        with patch.object(study,"_checkpoint_status",return_value=status), \
             self.assertRaisesRegex(ValueError,"混用"):
            study.verify_checkpoint(work,ctx)

    def test_queue_thread_failure_is_persisted(self):
        key,_=self.register(dict(seeds=[19]))
        with patch("experiment_queue.threading.Thread.start",side_effect=RuntimeError("no thread")), \
             self.assertRaisesRegex(ValueError,"无法启动批量实验"):
            self.app.experiments.start(key)
        self.assertIsNone(self.app.experiments.key)
        self.assertIsNone(self.app.experiments.current)
        self.assertIsNone(self.app.worker)
        self.assertEqual(plan.read(self.app,key)[1]["state"],"error")
        self.app.stop()

    def test_resume_binds_computation_and_registered_version(self):
        key,batch=self.register(dict(engine="gpu",flights=["grouped"],seeds=[19]))
        path,cfg=plan.ensure_ready(self.app,batch,batch["tasks"][0])
        version=st.read(path/"version.json")
        original=st.sha(path/"version.json")
        version["components"]["ui/labels.js"]="display-only"
        with patch("records.provenance",return_value=version):
            longjob.inputs(path,self.app.cases,cfg,experiment=batch)
        for field in ("python","data_order"):
            with patch("records.provenance",return_value=dict(version,**{field:"other"})), \
                 self.assertRaisesRegex(ValueError,"原版本续算"):
                longjob.inputs(path,self.app.cases,cfg)
        other=dict(batch,version=dict(batch["version"],python="old"))
        for altered in (other,dict(batch,engine_sha256="0"*64)):
            with self.assertRaisesRegex(ValueError,"实验登记"):
                self.app.experiments.attempt(altered,{},path,cfg)
        self.assertEqual(st.sha(path/"version.json"),original)
        self.assertEqual(plan.read(self.app,key)[1]["attempts"],{})

    def test_resume_rejects_substituted_mode_and_changed_sources(self):
        key,batch=self.register(dict(engine="gpu",flights=["grouped"],seeds=[19]))
        row=batch["tasks"][0]
        path,cfg=plan.ensure_ready(self.app,batch,row)
        request=path/"request.json"
        old=request.read_bytes()
        longjob.inputs(path,self.app.cases,cfg)
        version=st.read(path/"version.json")
        version["components"]["settings.py"]="0"*64
        with patch("records.provenance",return_value=version),self.assertRaisesRegex(ValueError,"程序已改变"):
            longjob.inputs(path,self.app.cases,cfg)
        self.assertEqual(request.read_bytes(),old)
        # These modes share a photon path, but cannot share a job or receipt.
        stale=dict(cfg,flight="hybrid")
        longjob._atomic(request,stale)
        with self.assertRaises(ValueError):plan.ensure_ready(self.app,batch,row)
        self.assertEqual(st.read(request),stale)
        self.assertEqual(plan.read(self.app,key)[1]["attempts"],{})

    def test_case_options(self):
        value=dict(organs=["Central"],limits=dict(core=.02,organs={"Central":.03}),
                   extra_boxes=[[[-20,20],[-20,20],[-10,10]]])
        q=dict(self.spec,case_options=dict(ctblank=value))
        batch,view=plan.prepare(self.app,q)
        self.assertEqual(batch["templates"][0]["cfg"]["scoring"]["limits"],value["limits"])
        for options in [dict(ctwrong=value),dict(ctblank={"grid":{}}),dict(ctblank=dict(organs=["Missing"])),
                        dict(ctblank=dict(limits={"core":0.}))]:
            with self.assertRaises(ValueError):plan.prepare(self.app,dict(q,case_options=options))
        with self.assertRaises(ValueError):plan.prepare(self.app,dict(q,storage="compact"))

    def test_pause_after_receipt(self):
        key,batch=self.register()
        def pause(path):
            self.assertFalse(self.app.idle(-1))
            for op in [self.app.doctor,self.app.select_case,self.app.stop,lambda:self.app.run({}),
                       lambda:self.app.experiments.start(key)]:
                with self.assertRaises(ValueError):op()
            self.finish(path)
            self.app.experiments.pause(key)
        result=self.simulate(key,pause)
        self.assertEqual((result["state"],result["done"]),("paused",1))
        self.assertEqual(self.simulate(key)["state"],"complete")
        self.assertEqual(self.calls,[r["job"] for r in batch["tasks"]])
        with self.assertRaises(ValueError):self.app.experiments.start(key)

    def test_pause_running(self):
        key,batch=self.register()
        def pause(path):
            self.app.experiments.pause(key)
            self.assertTrue((path/"pause.request").exists())
            self.app._terminal(path,"paused","分段保存")
        result=self.simulate(key,pause)
        self.assertEqual((result["state"],result["done"]),("paused",0))
        with self.assertRaises(ValueError):self.app.resume(batch["tasks"][0]["job"])
        def finish(path):
            self.assertFalse((path/"pause.request").exists())
            self.finish(path)
        self.assertEqual(self.simulate(key,finish)["done"],2)
        self.assertEqual(len(set(self.calls)),2)

    def test_publication_crash(self):
        key,batch=self.register()
        row=batch["tasks"][0]
        path,cfg=plan.ensure_ready(self.app,batch,row)
        records.persist(path,dict(records.initial(path),experiment=key))
        st.write(path/records.RECEIPT,dict(id=path.name))
        directory=plan.folder(self.app,key)
        state=plan.read(self.app,key)[1]
        state.update(state="running",active=path.name,attempts={path.name:[dict(state="running")]})
        longjob._atomic(directory/"state.json",state)
        self.app=workbench.Studio(self.root)
        self.app.environment["state"]="ready"
        self.assertEqual(self.app.experiments.detail(key)["state"],"paused")
        result=self.simulate(key)
        self.assertEqual(result["state"],"complete")
        self.assertEqual(self.calls,[batch["tasks"][1]["job"]])
        self.assertEqual(result["tasks"][0]["attempts"][0]["state"],"interrupted")
        self.assertEqual(st.read(path/records.HISTORY)["state"],"complete")

    def test_damaged_receipt_blocks_resume(self):
        key,batch=self.register()
        def pause(path):
            self.finish(path)
            self.app.experiments.pause(key)
        self.assertEqual(self.simulate(key,pause)["done"],1)
        receipt=self.app.results/self.calls[0]/records.RECEIPT
        receipt.write_bytes(b"changed")
        self.assertEqual(self.simulate(key)["state"],"error")
        self.assertEqual(len(self.calls),1)
        with self.assertRaises(ValueError):queue.document(self.app,key,"summary.json")

    def test_damaged_design_and_path(self):
        key,batch=self.register()
        bad=dict(batch["tasks"][0],job="../../danger")
        with self.assertRaises(ValueError):plan.ensure_ready(self.app,batch,bad)
        batch["tasks"][0]["packets"]+=50
        longjob._atomic(plan.folder(self.app,key)/"design.json",batch)
        with self.assertRaises(ValueError):plan.read(self.app,key)
        view=queue.action(self.app,dict(action="list"))
        self.assertEqual(next(r for r in view["queue"] if r["id"]==key)["state"],"invalid")

    def test_aggregate(self):
        def score(seed,value):
            return dict(seed=seed,template=0,packets=100,flight="standard",
                        scores=[dict(arm="cpu",score_id="r2",name="=A1",owner=2,role="GTV",
                                     coverage_state="full",mean_uGy_per_million=value,pvdr=None)])
        rows=[score(1,5.),score(2,9.)]
        group=summary.aggregate(rows,[1,2])[0]
        metric=group["scores"][0]["metrics"]
        self.assertAlmostEqual(metric["mean_uGy_per_million"]["se"],2.)
        self.assertEqual(metric["mean_uGy_per_million"]["mean"],7.)
        self.assertIsNone(metric["pvdr"]["mean"])
        self.assertIsNone(summary.aggregate(rows[:1],[1])[0]["scores"][0]["metrics"]["mean_uGy_per_million"]["se"])
        with self.assertRaises(ValueError):summary.aggregate(rows+rows[:1],[1,2])
        self.assertIn(b"'=A1",summary.csv_bytes(rows[0]["scores"]))
        mixed=[score(1,0.),score(2,None)]
        self.assertIsNone(summary.aggregate(mixed,[1,2])[0]["scores"][0]["metrics"]["mean_uGy_per_million"]["mean"])


if __name__=="__main__":unittest.main()
