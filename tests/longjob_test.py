"""Exercise the real desktop controller and checkpoint store on a tiny phantom."""
import io
from pathlib import Path
import shutil
import sys
import unittest
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
sys.path.insert(0,str(Path(__file__).resolve().parent))
import longmeasure_test as fixture
import display
import longjob
import measure
import records
import server
import settings as st
import workbench


class Pipeline(unittest.TestCase):
    def test_only_one_successor_and_no_duplicate_request(self):
        paths=[Path("staging")/records.identifier() for _ in range(4)]
        with patch.object(workbench,"command",return_value=["--job","stage"]), \
             patch.object(workbench.subprocess,"Popen") as start:
            pipe=start.return_value.stdin=io.BytesIO()
            session=workbench._CTSession()
            session.start(paths[0],{},paths[1])
            with self.assertRaises(ValueError):session.start(paths[2],{})
            with self.assertRaises(ValueError):session.start(paths[1],{},Path("wrong")/paths[2].name)
            session.start(paths[1],{})
            session.start(paths[2],{},paths[3])
            session.start(paths[3],{})
            self.assertEqual(start.call_count,1)
            self.assertEqual(pipe.getvalue().decode().splitlines(),
                             [paths[1].name,"WAIT",paths[2].name,paths[3].name,"WAIT"])

    def test_low_resources_keep_serial_accounting(self):
        from types import SimpleNamespace
        import dosegrid
        ctx=SimpleNamespace(cost={"disk_bytes":10000,"launch_bytes":2000})
        with patch.object(longjob.geo,"count",return_value=1000), \
             patch.object(shutil,"disk_usage") as space, patch.object(dosegrid,"available_memory") as ram:
            ram.return_value=1<<30
            space.return_value.free=10000
            self.assertFalse(longjob._can_queue(Path("."),ctx,None))
            space.return_value.free=1<<30
            self.assertTrue(longjob._can_queue(Path("."),ctx,None))
            ram.return_value=1<<20
            self.assertFalse(longjob._can_queue(Path("."),ctx,None))


class Recovery(unittest.TestCase):
    def setUp(self):
        self.f=fixture.LongTallies()
        self.f.setUp()
        self.addCleanup(self.f.doCleanups)
        self.root=self.f.root
        self.cfg=self.f.cfg
        self.short_cfg=dict(self.cfg,packets=100)
        self.short_cfg.pop("long_run")
        self.cache={}
        self.launched=[]
        self.after_launch=lambda _:None
        for context in (
            patch.object(records,"catalog",return_value=([dict(id=self.f.case.name,
                points=self.cfg["points"],digest=st.sha(self.f.case/"case.json"))],0)),
            patch.object(display,"make",return_value=b"report"),
            patch.object(workbench,"launch",side_effect=self.launch),
            patch.object(measure,"evaluate",side_effect=self.evaluate),
        ):
            context.start()
            self.addCleanup(context.stop)
        self.restart()

    def restart(self):
        self.app=workbench.Studio(self.root)
        self.app.environment.update(state="ready")

    def launch(self,folder,notify):
        notify(23,"synthetic")
        cfg=st.read(folder/"request.json")
        self.launched.append(cfg["seed"])
        self.after_launch(folder.parent.parent.name)
        notify(76,"done")

    def evaluate(self,folder,cases,cfg):
        k=next(i for i in range(len(st.segment_plan(self.cfg)))
               if cfg==st.segment_config(self.cfg,i))
        if k not in self.cache:
            self.cache[k]=self.f.segment(k,[1.+k]*(cfg["packets"]//50))
        data,result=self.cache[k]
        for p in data.iterdir():
            if p.is_dir():shutil.copytree(p,folder/p.name)
            elif p.name!="request.json":shutil.copyfile(p,folder/p.name)
        return result

    def wait(self,state):
        self.app.worker.join(15)
        self.assertFalse(self.app.worker.is_alive())
        self.assertIsNone(self.app.active)
        self.assertEqual(len(self.app.history),1)
        job=self.app.history[0]
        self.assertEqual(job["state"],state,job["detail"])
        self.key=job["id"]
        self.path=self.app.results/self.key
        return job

    def resume(self):
        self.after_launch=lambda _:None
        self.restart()
        server.change(self.app,"resume",dict(id=self.key))
        self.wait("complete")
        self.assertFalse((self.path/longjob.HEAD).exists())
        for name in ("publishing","staging","checkpoints"):
            self.assertFalse((self.path/name).exists())
        self.restart()
        self.assertEqual(self.app.history[0]["state"],"complete")
        return records.verify(self.path,self.app.cases)

    def check_failed_short(self,text):
        self.assertIsNone(self.app.active)
        self.assertFalse(self.launched)
        previous=self.app.history[0]
        self.assertEqual(previous["state"],"error")
        self.assertIn(text,previous["detail"])
        self.app.stop()
        self.restart()
        self.assertEqual(self.app.history[0],previous)
        # An ordinary second submission must not be blocked by an orphan.
        with patch.object(workbench,"launch",side_effect=workbench.Cancelled()):
            key=self.app.run(self.short_cfg)
            self.app.worker.join(10)
        self.assertIsNone(self.app.active)
        self.assertNotEqual(key,previous["id"])
        self.assertEqual(self.app.history[0]["state"],"cancelled")
        self.app.stop()

    def test_short_thread_creation_failure(self):
        with patch("workbench.threading.Thread",side_effect=RuntimeError("no thread")), \
             self.assertRaisesRegex(ValueError,"计算线程"):
            self.app.run(self.short_cfg)
        self.assertIsNone(self.app.worker)
        self.check_failed_short("计算线程")

    def test_short_thread_start_failure(self):
        with patch("workbench.threading.Thread.start",side_effect=RuntimeError("no thread")), \
             self.assertRaisesRegex(ValueError,"计算线程"):
            self.app.run(self.short_cfg)
        self.assertIsNone(self.app.worker)
        self.check_failed_short("计算线程")

    def test_short_initial_read_failure(self):
        def fail_request(path):
            if path.name=="request.json":raise PermissionError("busy")
            return st.sha(path)
        with patch.object(workbench,"sha",side_effect=fail_request):
            self.app.run(self.short_cfg)
            self.wait("error")
        self.check_failed_short("读取本次任务输入")

    def test_failed_resume_keeps_checkpoint_and_can_retry(self):
        self.after_launch=lambda key:self.app.pause(key)
        self.app.run(self.cfg)
        self.wait("paused")
        head=(self.path/longjob.HEAD).read_bytes()
        with patch("workbench.threading.Thread.start",side_effect=RuntimeError("no thread")), \
             self.assertRaisesRegex(ValueError,"计算线程"):
            self.app.resume(self.key)
        self.assertIsNone(self.app.active)
        self.assertIsNone(self.app.worker)
        self.assertTrue(self.app.history[0]["resumable"])
        self.assertEqual(self.app.history[0]["state"],"error")
        self.assertEqual((self.path/longjob.HEAD).read_bytes(),head)
        self.resume()
        self.assertEqual(len(self.launched),len(st.segment_plan(self.cfg)))

    def test_history_keeps_progress_without_offering_incompatible_resume(self):
        self.after_launch=lambda key:server.change(self.app,"pause",dict(id=key))
        server.change(self.app,"run",self.cfg)
        paused=self.wait("paused")
        archive={name:st.sha(self.path/name) for name in (longjob.HEAD,"version.json",records.HISTORY)}
        original=records.provenance(compute_only=True)
        for rel,compatible in (("ui/title.js",True),("settings.py",False)):
            version=dict(original,components={**original["components"],rel:"0"*64})
            with self.subTest(rel=rel),patch.object(records,"provenance",return_value=version):
                self.restart()
                job=self.app.history[0]
                self.assertEqual(job["resumable"],compatible)
                self.assertEqual(job["state"],"paused")
                self.assertEqual(job["live"]["packets"],paused["live"]["packets"])
                self.assertEqual(job["config"],paused["config"])
                if not compatible:
                    self.assertIn("原版本",job["detail"])
                    with self.assertRaises(ValueError):self.app.resume(job["id"])
                self.assertEqual({name:st.sha(self.path/name) for name in archive},archive)
        self.resume()

    def test_pause_and_restore_from_stale_running_job(self):
        self.after_launch=lambda key:server.change(self.app,"pause",dict(id=key))
        server.change(self.app,"run",self.cfg)
        job=self.wait("paused")
        self.assertEqual(job["live"]["photons"],960000)
        live=longjob.restore_live(self.path,self.cfg)
        self.assertEqual(live["decision"],job["live"]["decision"])
        self.assertEqual(live["decision"]["limits"],{"region_rse":.0125,"worst_rse":.05})
        records.persist(self.path,records.initial(self.path))
        self.restart()
        self.assertEqual(self.app.history[0]["state"],"paused")
        self.assertEqual(self.app.history[0]["live"]["packets"],100)
        result=self.resume()
        self.assertEqual(result["long_run"]["seed_list"],self.launched)
        self.assertEqual(result["long_run"]["packets"],250)
        self.assertEqual(result["devices"]["gpu"]["photons"],2_400_000)
        with self.assertRaises(ValueError):self.app.resume(self.key)

    def test_cancel_in_second_segment(self):
        def cancel(k):
            if len(self.launched)==2:server.change(self.app,"cancel",dict(id=k))
        self.after_launch=cancel
        self.app.run(self.cfg)
        self.assertEqual(self.wait("cancelled")["live"]["segments"],1)
        result=self.resume()
        self.assertEqual(self.launched[1],self.launched[2])
        self.assertEqual(result["long_run"]["seed_list"],self.launched[:2])

    def test_disk_exhaustion_keeps_last_verified_history(self):
        free=shutil.disk_usage(self.root)
        with patch.object(shutil,"disk_usage",return_value=free) as capacity:
            def exhaust(key):
                capacity.return_value=free._replace(free=1)
            self.after_launch=exhaust
            self.app.run(self.cfg)
            job=self.wait("error")
            self.assertIn("空间",job["detail"])
            self.assertEqual(longjob.restore_live(self.path,self.cfg)["segments"],1)
            self.assertEqual(len(self.launched),1)
            self.assertFalse((self.path/records.RECEIPT).exists())
        result=self.resume()
        self.assertEqual(result["long_run"]["seed_list"],self.launched)
        self.assertEqual(len(set(self.launched)),2)

    def test_interrupted_commit(self):
        original=longjob._atomic
        def interrupted(path,body):
            if len(body["trend"])==2:raise OSError("mock failure")
            original(path,body)
        with patch.object(longjob,"_atomic",side_effect=interrupted):
            self.app.run(self.cfg)
            self.wait("error")
        self.assertEqual(longjob.restore_live(self.path,self.cfg)["segments"],1)
        result=self.resume()
        self.assertEqual(result["long_run"]["seed_list"],self.launched[:2])
        self.assertEqual(len(self.launched),3)

    def test_corrupt_checkpoint_not_reused(self):
        self.after_launch=self.app.pause
        self.app.run(self.cfg)
        self.wait("paused")
        stage=longjob._load(self.path,self.cfg)[0]
        (stage/"cpu"/"scores.f64").write_bytes(b"invalid")
        self.app.resume(self.key)
        self.wait("error")
        self.assertEqual(len(self.launched),1)
        self.assertFalse((self.path/records.RECEIPT).exists())

    def test_estimate_excludes_compilation_and_prices_each_launch(self):
        cfg=dict(self.cfg,packets=10000)
        observed=dict(trend=[{}],seconds=[105.],compute=[32.],overhead=[8.])
        self.assertEqual(longjob._live(cfg,observed)["eta_s"],32*9+8*3)

    def test_continuous_estimate_ignores_initialization_on_start_and_resume(self):
        cfg=dict(self.cfg,packets=550,scoring={"grid":{"spacing_mm":"native"}})
        head=dict(trend=[{}],seconds=[83.],compute=[70.],overhead=[8.])
        self.assertIsNone(longjob._live(cfg,head,resident_start=0)["eta_s"])
        head.update(trend=[{}]*2,seconds=[83.,16.],compute=[70.,12.],overhead=[8.,6.])
        self.assertEqual(longjob._live(cfg,head,resident_start=0)["eta_s"],56)
        self.assertIsNone(longjob._live(cfg,head,resident_start=1)["eta_s"])
        self.assertEqual(longjob._live(cfg,head,resident_start=0)["photons_per_s"],
                         100*st.photons_per_packet(cfg["points"])/16.)
        self.assertIsNone(longjob._live(cfg,head,resident_start=2)["photons_per_s"])
        self.assertIsNone(longjob._live(cfg,dict(trend=[],seconds=[]))["photons_per_s"])
        self.assertIsNone(longjob._live(cfg,dict(head,seconds=[0.,0.]))["photons_per_s"])

    def test_stopping_and_retry_finalization(self):
        self.cfg.update(packets=2000,adaptive=True)
        def same(folder,cases,cfg):
            idx=len(self.launched)-1
            self.cache[idx]=self.f.segment(idx,[1.]*(cfg["packets"]//50))
            return self.evaluate(folder,cases,cfg)
        with patch.object(measure,"evaluate",side_effect=same),patch.object(display,"make",side_effect=OSError()):
            self.app.run(self.cfg)
            self.wait("error")
        self.assertEqual(len(self.launched),2)
        result=self.resume()
        self.assertEqual(len(self.launched),2)
        self.assertTrue(result["long_run"]["met"])
        self.assertEqual(result["long_run"]["packets"],700)


if __name__=="__main__":unittest.main()
