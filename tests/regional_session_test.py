"""Resident launch credits must stop before each regional decision."""
from contextlib import ExitStack
import io
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import longjob
import settings as st
if sys.platform=="win32":
    # Exercise the protocol only. Windows has no WSL advisory file lock.
    from types import ModuleType
    with patch.dict(sys.modules,{"fcntl":ModuleType("fcntl")}):
        import transport as tr
else:
    import transport as tr
import workbench


def request():
    return dict(st.BASE,engine="gpu",phantom="case",case_id="ctsynthetic",
                scoring={"grid":{"spacing_mm":"native"},"storage":"standard","precision":"regional-v1"},
                adaptive=True,packets=4500,flight="grouped")


class Resident(unittest.TestCase):
    def test_input_ids_exhaustive_and_chunk_boundaries(self):
        self.assertFalse(tr._base_materials(b""))
        for atom in range(256):
            data=bytes([0,1,2,3,4,atom,0,4])
            self.assertEqual(tr._base_materials(data),max(data)<5)
        data=b"\x00\x04"*((1<<20)+1)
        self.assertTrue(tr._base_materials(data))
        for i in (0,2**20-1,2**20,len(data)-1):
            self.assertFalse(tr._base_materials(data[:i]+b"\x05"+data[i+1:]))

    def test_session_opt_in_only(self):
        cfg=request()
        driver=workbench.desktop_driver(cfg)
        self.assertEqual(driver.ct_session.driver_mode,"--session-fast-grouped")
        with patch.object(longjob,"_execute") as run:
            longjob.execute(None,None,cfg,driver,None,None)
            self.assertTrue(run.call_args.kwargs["resident"])
        del cfg["scoring"]["precision"]
        del cfg["flight"]
        with patch.object(longjob,"_execute") as run:
            longjob.execute(None,None,cfg,workbench.desktop_driver(cfg),None,None)
            self.assertFalse(run.call_args.kwargs.get("resident",False))

    def test_worker_rejects_premature_credit_after_resume(self):
        with tempfile.TemporaryDirectory() as d,patch.object(sys,"stdin") as source:
            w=tr.CTWorker(Mock())
            w.owner=Path(d)
            w.plan=request()
            w.first_index=17
            w.request=Mock(side_effect=AssertionError("allowed"))
            for done in (20,30,40,45):
                w.index=done-1-w.first_index
                source.buffer=io.BytesIO(b"WAIT\nnext\n")
                w.prime()
                with self.assertRaisesRegex(tr.Problem,"联合判断"):w.prime()
            w.request.assert_not_called()
            w.driver.prepare.assert_not_called()
            w.index=1
            source.buffer=io.BytesIO(b"next\n")
            with self.assertRaisesRegex(AssertionError,"allowed"):w.prime()
            w.request.assert_called_once_with(b"next\n",2)

    def exercise(self,start,met):
        cfg=request()
        def head(n):
            return dict(trend=[{}]*n,compute=[.5]*n,overhead=[.5]*n,seconds=[1.]*n)
        grants={}
        class Driver:
            driver_mode="--session-fast-grouped"
            finish=Mock()
            def __call__(self,path,report,next_path):
                i=len(grants)+start
                self_cfg=st.read(path/"request.json")
                if self_cfg!=st.segment_config(cfg,i):raise AssertionError("mismatched current seed")
                if next_path and st.read(next_path/"request.json")!=st.segment_config(cfg,i+1):
                    raise AssertionError("mismatched next seed")
                grants[i+1]=bool(next_path)
        driver=Driver()
        live=[]
        prev={"pool_trial":"fast-grouped"}
        def commit(*_):return head(start+len(grants))
        with tempfile.TemporaryDirectory() as d,ExitStack() as stack:
            root=Path(d)/"job"
            root.mkdir()
            prior=Path(d)/"previous" if start else None
            def stub(name,**kw):return stack.enter_context(patch(name,**kw))
            for name in ("inputs","space","_prune"):stub("longjob."+name)
            stub("longjob._load",return_value=(prior,head(start)))
            stub("longjob._commit",side_effect=commit)
            stub("longjob._publish",return_value=True)
            stub("longjob._can_queue",return_value=True)
            stub("longjob.geo.from_case")
            stub("dosegrid.verify_capacity")
            stub("scoring.estimate",return_value={"analysis_bytes":1})
            stub("study_regions.Context",return_value=SimpleNamespace(cost={"analysis_bytes":1}))
            stub("lattice_precision_online.estimate",return_value=dict(working_bytes=1,warning=None,reason=None))
            stub("study_job.verify_checkpoint",return_value=prev)
            stub("study_job.add",side_effect=lambda *a,**kw:dict(prev,met=start+len(grants)==met))
            result=longjob._execute(root,Path(d),cfg,driver,lambda *a:None,live.append,resident=True)
        self.assertTrue(result)
        driver.finish.assert_called_once_with()
        stop=met or 45
        self.assertEqual([row["segments"] for row in live],list(range(start,stop+1)))
        self.assertEqual(grants,{i:i not in (20,30,40,45) for i in range(start+1,stop+1)})

    def test_early_finish_and_nondecadal_budget(self):
        for start,stop in ((0,40),(17,40),(20,None),(39,None),(42,None)):
            with self.subTest(start=start,stop=stop):self.exercise(start,stop)

    def test_live_history_is_compact(self):
        status=dict(streak=2,checks=[dict(streak=2,remaining=0)],pending=[],
                    regional=dict(state="wide",streak=0,remaining=3,checks=[{}]*10,summary=[{}],history_sha256="x"))
        live=longjob._decision(status)
        self.assertEqual(live["regional"],dict(state="wide",streak=0,remaining=3))
        self.assertEqual(len(status["regional"]["checks"]),10)
