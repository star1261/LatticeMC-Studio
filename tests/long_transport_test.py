"""Validate staged WSL requests on either host, without CUDA or patient data."""
import io
import os
from pathlib import Path
import re
import sys
import tempfile
from types import ModuleType
import unittest
from unittest.mock import Mock, patch
import zipfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import settings as st

if os.name == "nt":
    # No lock or native process is used by these input validation tests.
    with patch.dict(sys.modules, {"fcntl": ModuleType("fcntl")}):
        import transport as tr
else:
    import transport as tr


class StagedTransport(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.base = Path(temp.name).resolve()
        self.run = self.base / "results" / "20261218-110304-12345678"
        self.part = self.run / "staging" / "20261218-110305-87654321"
        self.part.mkdir(parents=True)

    def runtime_fixture(self):
        b=tr.Backend.__new__(tr.Backend)
        b.exe=self.base/"lattice_gpu"
        b.nav=self.base/"nav"
        b.fresh=None
        b.libs={"gpu":self.base/"gpu"}
        b.orange=self.base/"orange"
        b.capture=Mock(return_value="local fixture")
        b.library_env=Mock(return_value={})
        b.check_cancel=Mock()
        libs=[b.nav/"lib"/n for n in tr.LIBS]
        files=[b.exe,*libs,b.orange/"rect.json",b.libs["gpu"]/"fingerprint.json",
               b.libs["gpu"]/"changes.json",b.nav/"plan.json",b.nav/"lib/fingerprint.json",
               b.nav/"verified.json"]
        for path in files:
            path.parent.mkdir(parents=True,exist_ok=True)
            path.write_bytes(path.name.encode("utf8"))
        b.verified={path:st.sha(path) for path in files}
        return b,libs

    def test_one_full_runtime_check_per_advance(self):
        b,libs=self.runtime_fixture()
        links=[(f.name,str(f)) for f in libs]
        with patch.object(tr.re,"findall",return_value=links),patch.object(st,"sha",wraps=st.sha) as sha:
            for step in range(2):
                folder=self.part/str(step)
                folder.mkdir()
                checked=b.precheck_runtime()
                self.assertEqual(set(checked),{b.exe,*libs})
                b.links(b.exe,"gpu",folder,True,checked=checked)
                self.assertEqual(checked,{})
                self.assertEqual(len((folder/"proof.txt").read_text("utf8").splitlines()),len(b.verified))
            self.assertEqual(b.capture.call_count,2)
            for p in b.verified:
                self.assertEqual(sum(call.args[0]==p for call in sha.call_args_list),2,p)

    def test_changed_runtime_during_precheck_and_before_credit(self):
        b,libs=self.runtime_fixture()
        saved=b.recorded
        def changed(path,expected):
            saved(path,expected)
            if path==libs[0]:
                path.write_bytes(b"different")
        with patch.object(b,"recorded",side_effect=changed):
            with self.assertRaises(tr.Problem):b.precheck_runtime()
        libs[0].write_bytes(libs[0].name.encode("utf8"))
        checked=b.precheck_runtime()
        libs[1].write_bytes(b"changed after early hash")
        with patch.object(tr.re,"findall",return_value=[(f.name,str(f)) for f in libs]):
            with self.assertRaises(tr.Problem):
                b.links(b.exe,"gpu",self.part,True,checked=checked)
        self.assertFalse((self.part/"proof.txt").exists())

    def test_early_checks_do_not_request_or_launch_a_field(self):
        driver=Mock(pool_trial="fast-grouped")
        worker=tr.CTWorker(driver)
        worker.owner=self.run
        worker.plan=dict(st.BASE,packets=300)
        worker.first_index=0
        with patch.object(sys,"stdin") as source,patch.object(worker,"request") as request, \
                patch.object(st,"segment_plan",return_value=[100,100,100]), \
                patch.object(st,"regional_precision",return_value=False):
            source.buffer=io.BytesIO(b"WAIT\n"*5)
            worker.prime()  # active field, no successor authorized
            worker.index=2
            worker.prime()  # last field
            worker.index=1
            with patch.object(st,"regional_precision",return_value=True), \
                    patch.object(st,"regional_check",return_value=True):
                worker.prime()
            driver.pool_trial="fast-hybrid"
            worker.prime()
            driver.pool_trial="fast-grouped"
            (self.run/"pause.request").touch()
            worker.prime()
            driver.precheck_runtime.assert_called_once_with()
            request.assert_not_called()
            driver.prepare.assert_not_called()
            self.assertFalse(worker.prepared_at)

    def test_flight_cache_requires_an_explicit_synthetic_trial(self):
        cfg=dict(st.BASE,phantom="case",case_id="ctsynthetic",save_grid=True,
                 scoring_grid=dict(spacing_mm="native"))
        key="LAB_CT_FLIGHT_CACHE"
        with patch.dict(os.environ,{key:"1","LAB_CT_FLIGHT_TEST":"walk","LAB_CT_QUEUE":"separate"}):
            self.assertFalse(any(k.startswith("LAB_CT_") for k in tr.clean_environment()))
            default=tr.native_settings(cfg,"gpu")
            self.assertNotIn(key,default)
        for mode,value in (("reuse",1),("verify",2)):
            self.assertEqual(tr.CACHE_TRIALS["--session-cache-"+mode],value)
            flags=tr.native_settings(cfg,"gpu",cache_trial=value)
            self.assertEqual(flags.pop(key),str(value))
            self.assertEqual(flags,default)
        for bad in (dict(cfg,engine="cpu"),dict(cfg,engine="pair"),dict(cfg,flight="woodcock"),
                    dict(cfg,case_id="ctdemo"),dict(cfg,adaptive=True),st.BASE,
                    {k:v for k,v in cfg.items() if k!="scoring_grid"}):
            with self.assertRaises(tr.Problem):tr.native_settings(bad,"gpu",cache_trial=1)
        with self.assertRaises(tr.Problem):tr.native_settings(cfg,"cpu",cache_trial=1)
        with self.assertRaises(tr.Problem):tr.native_settings(cfg,"gpu",cache_trial=3)

    def test_only_research_launcher_selects_cache_driver(self):
        from integration_resident import launcher,workbench
        with patch.object(workbench,"command",side_effect=lambda path:["--job",path.name]), \
             patch.object(workbench.subprocess,"Popen") as start:
            for mode in ("verify","reuse",None):
                session=launcher(True,mode).ct_session()
                session.start(self.part,{})
                flag="--session-cache-"+mode if mode else "--session"
                self.assertEqual(start.call_args.args[0],[flag,self.part.name])
            with self.assertRaises(ValueError):launcher(False,"verify")
            with self.assertRaises(ValueError):launcher(True,"unknown")
            self.assertEqual(start.call_count,3)

    def test_history_experiment_is_isolated_and_uses_constant_session_capacity(self):
        from integration_resident import launcher
        cfg=dict(st.BASE,packets=100,phantom="case",case_id="ctsynthetic",save_grid=True,
                 scoring_grid=dict(spacing_mm="native"),points=[[0,0,0]]*7)
        with patch.dict(os.environ,LAB_CT_POOL="1",LAB_CT_HISTORY="1",LAB_CT_TAIL="1"):
            self.assertFalse(any(k.startswith("LAB_CT_") for k in tr.clean_environment()))
            self.assertFalse({"LAB_CT_POOL","LAB_CT_HISTORY","LAB_CT_TAIL"} &
                             tr.native_settings(cfg,"gpu").keys())
        self.assertEqual(tr.pool_slots(1),32768)
        self.assertEqual(tr.pool_slots(660000),98304)
        self.assertEqual(tr.pool_slots(9000000),131072)
        with self.assertRaises(tr.Problem):tr.pool_slots(0)
        for mode in ("history","pool","positron"):
            launch=launcher(True,None,mode)
            self.assertEqual(launch.ct_session.driver_mode,"--session-"+mode)
            flags=tr.native_settings(cfg,"gpu",pool_trial=mode,capacity=150)
            self.assertEqual(flags,tr.native_settings(dict(cfg,packets=150),"gpu",pool_trial=mode))
            self.assertEqual(flags["LAB_CT_HISTORY"],"1")
            self.assertEqual(flags.get("LAB_CT_POOL"),None if mode=="history" else "1")
            self.assertEqual(flags["LAB_SLOTS"],"65536" if mode=="history" else "131072")
            self.assertEqual(flags["LAB_CHARGE_PATH"],"6" if mode=="positron" else "4")
            for altered in (dict(cfg,case_id="ctdemo"),dict(cfg,adaptive=True),dict(cfg,engine="pair"),
                            dict(cfg,flight="woodcock"),dict(cfg,packets=200),st.BASE,
                            {k:v for k,v in cfg.items() if k!="scoring_grid"}):
                with self.assertRaises(tr.Problem):tr.native_settings(altered,"gpu",pool_trial=mode)
        with self.assertRaises(tr.Problem):tr.native_settings(cfg,"gpu",pool_trial="pool",cache_trial=1)
        with self.assertRaises(tr.Problem):tr.native_settings(cfg,"cpu",pool_trial="history")
        with self.assertRaises(tr.Problem):tr.native_settings(cfg,"gpu",pool_trial="invalid")
        with self.assertRaises(ValueError):launcher(True,"reuse","pool")

    def test_cache_proof_checks_each_segment_and_rejects_inactive_mode(self):
        from integration_resident import cache_metrics
        plain=b"gamma_port_steps=10 gamma_port_choices=1 invalid=0\n"
        marker=b"ct_flight_cache=2 cache_hits=8 cache_refreshes=2\n"
        good=marker+plain
        self.assertIsNone(cache_metrics([plain],None))
        self.assertEqual(cache_metrics([good,good],"verify"),
                         dict(mode="verify",hits=16,refreshes=4,hit_fraction=.8))
        self.assertEqual(cache_metrics([good.replace(b"cache=2",b"cache=1")],"reuse")["hits"],8)
        for bad in (plain,marker,marker+good,good+plain,good.replace(b"invalid=0",b"invalid=1"),
                    good.replace(b"hits=8",b"hits=7"),good.replace(b"hits=8",b"hits=9")):
            with self.assertRaises(ValueError):cache_metrics([good,bad],"verify")
        with self.assertRaises(ValueError):cache_metrics([good],None)
        with self.assertRaises(ValueError):cache_metrics([good],"reuse")
        cold=b"ct_flight_cache=2 cache_hits=0 cache_refreshes=10\n"+plain
        with self.assertRaises(ValueError):cache_metrics([cold],"verify")

    def test_cache_trial_compares_discrete_histories(self):
        from integration_resident import compare_histories,sj
        def proof(root,changed=None):
            (root/"gpu").mkdir(exist_ok=True)
            data=io.BytesIO()
            with zipfile.ZipFile(data,"w") as part:
                for key in ("packet-hashes.csv","incident.csv","series.csv","gamma-actions.csv"):
                    part.writestr(key,b"changed" if key==changed else b"original")
            with zipfile.ZipFile(root/"gpu"/sj.PROOF,"w") as out:
                out.writestr("000000.zip",data.getvalue())
        proof(self.run)
        proof(self.part)
        compare_histories(self.run,self.part)
        for item in ("packet-hashes.csv","incident.csv","series.csv","gamma-actions.csv"):
            proof(self.part,item)
            with self.assertRaisesRegex(ValueError,item):compare_histories(self.run,self.part)

    def test_resident_rejects_wrong_seed_order_or_changed_material(self):
        worker=tr.CTWorker(Mock())
        worker.owner=self.run
        worker.plan=dict(st.BASE,packets=350,scoring={"grid":{"spacing_mm":"native"}})
        worker.first_index=0
        worker.first_ct=({"shape":[1,1,1]},b"a",b"b")
        expected=st.segment_config(worker.plan,1)
        st.write(self.part/"request.json",expected)
        line=(self.part.name+"\n").encode("ascii")
        with patch.object(tr,"job_config",return_value=(expected,worker.first_ct)):
            self.assertEqual(worker.request(line,1)[0],self.part)
            with self.assertRaises(tr.Problem):worker.request(line,2)
            with self.assertRaises(tr.Problem):worker.request(b"../\n",1)
        with patch.object(tr,"job_config",return_value=(expected,({},b"wrong",b"b"))):
            with self.assertRaises(tr.Problem):worker.request(line,1)

    def test_no_speculative_submission_on_pause_or_memory_pressure(self):
        worker=tr.CTWorker(Mock())
        worker.owner=self.run
        with patch.object(sys,"stdin") as source:
            source.buffer=io.BytesIO(b"WAIT\n"+self.part.name.encode("ascii")+b"\n")
            worker.prime()
            (self.run/"pause.request").touch()
            worker.prime()
            worker.driver.prepare.assert_not_called()
            with self.assertRaises(tr.Cancelled):worker.prime()

    def test_writer_failure_or_partial_receipt_is_not_a_result(self):
        worker=tr.CTWorker(Mock())
        worker.child=Mock()
        worker.child.poll.return_value=1
        sink=io.BytesIO()
        (self.part/"score-summary.tmp").write_bytes(b"partial")
        with self.assertRaises(tr.Problem):worker.complete_write(self.part,sink)
        done=self.part/"score-summary.ready"
        done.write_bytes(b"scored_cells=24\n")
        with self.assertRaises(tr.Problem):worker.complete_write(self.part,sink)
        self.assertEqual(sink.getvalue(),b"")
        done.write_bytes(b"scored_cells=24\nsession_write_s=1\n")
        worker.complete_write(self.part,sink)
        self.assertEqual(sink.getvalue(),done.read_bytes())

    def test_woodcock_modes(self):
        import measure
        cases = self.base / "cases"
        case = cases / "ctdemo"
        case.mkdir(parents=True)
        st.write(case/"case.json",dict(points=st.SEVEN,grid_mm=6))
        cfg=dict(st.example(cases,case.name),engine="pair",flight="woodcock",packets=10000)
        checked=st.validated(cfg,cases)
        part=st.segment_config(checked,1)
        self.assertEqual(st.modes(part),("gpu","cpu"))
        self.assertEqual(tr.native_settings(part,"gpu")["LAB_WOODCOCK"],"1")
        self.assertNotIn("LAB_WOODCOCK",tr.native_settings(part,"cpu"))
        self.assertEqual(tr.native_settings(st.BASE,"gpu")["LAB_WOODCOCK"],"0")
        for bad in (dict(cfg,engine="cpu"),dict(st.BASE,flight="woodcock"),
                    dict(cfg,flight="experimental")):
            with self.assertRaises(ValueError):st.validated(bad,cases)
        line="flight_mode=woodcock wood_real=123 wood_exit=10 wood_null=309"
        self.assertEqual(measure.photon_flight(cfg,line)["real"],123)
        for bad in ("","flight_mode=standard",line+"\n"+line,line.replace("123","0")):
            with self.assertRaises(ValueError):measure.photon_flight(cfg,bad)
        with self.assertRaises(ValueError):measure.photon_flight(st.BASE,line)

    def test_precision_review_missing_and_threshold(self):
        import measure
        rows=[dict(kind=0,gpu=dict(rse=x)) for x in (None,.01,.011)]
        review=measure.precision_review(rows,["gpu"])
        self.assertEqual(review[0]["gpu"],dict(passed=1,missing=1,worst=.011))
        self.assertEqual(review[3]["gpu"]["worst"],None)

    def test_ct_segment_uses_owner_case(self):
        case = self.base / "cases" / "ctdemo"
        case.mkdir(parents=True)
        st.write(case / "ct-material.u8", bytes([3]) * 50**3)
        st.write(case / "gtv.bits", bytes([1]) * (300**3 // 8))
        meta = dict(points=st.SEVEN, grid_mm=6,
                    hashes={p.name: st.sha(p) for p in case.iterdir()})
        st.write(case / "case.json", meta)
        cfg = dict(st.BASE, phantom="case", case_id=case.name, layout="custom",
                   packets=8000, save_grid=True, adaptive=False, engine="pair")
        st.write(self.part / "request.json", cfg)
        checked, (n, mat, target) = tr.job_config(self.part)
        self.assertEqual(checked, st.validated(cfg, self.base / "cases"))
        self.assertEqual(n, 50)
        self.assertEqual(mat, (case / "ct-material.u8").read_bytes())
        self.assertEqual(target, (case / "gtv.bits").read_bytes())
        gpu = tr.native_settings(checked, "gpu")
        cpu = tr.native_settings(checked, "cpu")
        self.assertEqual(gpu["LAB_CT_TALLY"], "2")
        self.assertEqual(gpu["LAB_SOURCE_ENGINE"], "2")
        self.assertEqual(cpu["LAB_SOURCE_ENGINE"], "1")
        self.assertEqual(gpu["LAB_PRECISION_BP"], "0")
        self.assertEqual(cpu["LAB_PRECISION_BP"], "0")
        self.assertEqual(checked["packets"] // int(gpu["LAB_PACKET"]), 160)
        self.assertEqual(checked["packets"] // int(cpu["LAB_PACKET"]), 8000)
        # A changed material map is rejected even if the segment itself is intact.
        (case / "ct-material.u8").write_bytes(bytes([2]) * 50**3)
        with self.assertRaises(tr.Problem):
            tr.job_config(self.part)

    def test_legacy_and_staged_limits(self):
        direct = dict(st.BASE, packets=700, adaptive=True, save_grid=False)
        st.write(self.run / "request.json", direct)
        self.assertEqual(tr.job_config(self.run), (direct, None))
        for changes in (dict(packets=8050), dict(packets=800, adaptive=True),
                        dict(save_grid=False), dict(long_run=True)):
            with self.subTest(changes=changes):
                cfg = dict(st.BASE, save_grid=True)
                cfg.update(changes)
                (self.part / "request.json").write_bytes(st.canonical(cfg))
                with self.assertRaises(tr.Problem):
                    tr.job_config(self.part)
        cfg = dict(st.BASE, packets=100, save_grid=True, seed=10**9)
        (self.part / "request.json").write_bytes(st.canonical(cfg))
        self.assertEqual(tr.job_config(self.part), (cfg, None))

    def test_control_files(self):
        self.assertFalse(tr.cancellation_requested(None))
        self.assertFalse(tr.cancellation_requested(self.part))
        (self.run / "pause.request").touch()
        self.assertFalse(tr.cancellation_requested(self.part))
        (self.part / "cancel.request").touch()
        self.assertTrue(tr.cancellation_requested(self.part))
        self.assertFalse(tr.cancellation_requested(self.run))
        (self.part / "cancel.request").unlink()
        (self.run / "cancel.request").touch()
        self.assertTrue(tr.cancellation_requested(self.part))
        self.assertTrue(tr.cancellation_requested(self.run))
        with self.assertRaises(tr.Problem):
            tr.run_root(self.base / "results" / "bogus" / "staging" / self.part.name)

    def test_native_capacity_and_seed_contract(self):
        limits = (st.HOME / "src" / "RunLimits.hh").read_text(encoding="utf-8")
        native = int(re.search(r"max_packets\s*=\s*(\d+)", limits)[1])
        self.assertEqual(st.SEGMENT_LIMIT, native)
        for n in range(2, 65):
            yield_per_packet = st.photons_per_packet([None] * n)
            self.assertLess(yield_per_packet * native, 2**31)
            self.assertGreaterEqual(yield_per_packet * st.MAX_PACKETS, 10**10)

        for adaptive in (False, True):
            cfg = dict(st.BASE, packets=st.MAX_PACKETS, engine="pair",
                       adaptive=adaptive, seed=10**9, long_run=True)
            plan = st.segment_plan(cfg)
            self.assertEqual(sum(plan), cfg["packets"])
            source_seeds, transport_seeds = set(), set()
            for i, count in enumerate(plan):
                part = st.segment_config(cfg, i)
                self.assertEqual(part, st.validated(part, self.base / "cases"))
                self.assertEqual(count, part["packets"])
                self.assertLessEqual(count, native)
                self.assertTrue(part["save_grid"])
                self.assertFalse(part["adaptive"] or st.is_long(part))
                self.assertEqual(part["seed"], st.segment_config(cfg, i)["seed"])
                source_seeds.add(part["seed"])
                transport_seeds.add(st.seed2(part["seed"]))
            self.assertEqual(len(source_seeds), len(plan))
            self.assertEqual(len(transport_seeds), len(plan))
            self.assertEqual(st.segment_config(cfg, 0)["seed"], cfg["seed"])


if __name__ == "__main__":
    unittest.main()
