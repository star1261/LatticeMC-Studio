"""Faults before a worker is running must never block retry or shutdown."""
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
import workbench


class WorkerRecoveryTest(unittest.TestCase):
    def studio(self):
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        app=workbench.Studio(Path(tmp.name))
        app.environment.update(state="ready",cpu=True,gpu=True)
        return app

    def faults(self):
        for point in ("threading.Thread","threading.Thread.start"):
            with self.subTest(point=point):
                yield self.studio(),patch(point,side_effect=RuntimeError("no thread"))

    def test_doctor_failure_keeps_startup_and_retry_available(self):
        for app,fault in self.faults():
            with fault:
                app.doctor()
            env=app.snapshot()["environment"]
            self.assertEqual(env["state"],"error")
            self.assertIn("环境检查线程",env["message"])
            self.assertIsNone(app.doctor_thread)
            self.assertTrue(app.idle(-1))
            with patch("workbench.launch",side_effect=ValueError("模拟检查完成")):
                app.doctor()
                app.doctor_thread.join(5)
            self.assertEqual(app.environment["message"],"模拟检查完成")
            app.stop()

    def test_import_failure_allows_reopening_and_exit(self):
        for app,fault in self.faults():
            with fault,self.assertRaisesRegex(ValueError,"导入线程"):
                app.select_case()
            picker=app.snapshot()["picker"]
            self.assertEqual((picker["state"],picker["serial"]),("error",1))
            self.assertIn("导入线程",picker["message"])
            self.assertIsNone(app.import_thread)
            self.assertTrue(app.idle(-1))
            with patch("workbench.subprocess.run",return_value=subprocess.CompletedProcess([],0,b"")):
                app.select_case()
                app.import_thread.join(5)
            self.assertEqual((app.picker["state"],app.picker["serial"]),("closed",2))
            app.stop()

    def assert_recovered(self,app,lab,start,fault,label):
        with fault,self.assertRaisesRegex(ValueError,label):
            start()
        status=lab.status()
        self.assertFalse(status["busy"])
        self.assertEqual(status["task"]["state"],"error")
        self.assertIn(label,status["task"]["detail"])
        self.assertIsNone(lab.worker)
        self.assertTrue(app.idle(-1))
        # Exercise a second failed request to ensure no stale "busy" guard.
        with patch("threading.Thread.start",side_effect=RuntimeError("again")),self.assertRaisesRegex(ValueError,label):
            start()
        self.assertNotEqual(lab.status()["task"]["id"],status["task"]["id"])
        app.stop()

    def test_water_failures_release_busy_state(self):
        data=dict(ref={},plan_sha="a"*64,group=1,beam=1,engine="cpu",
                  spectrum="6mv",photons=96000,seed=1)
        with patch("rt_water._plan",return_value=({},data["plan_sha"],False)),patch("rt_delivery.select"):
            for app,fault in self.faults():
                self.assert_recovered(app,app.linac,lambda:app.linac.start(data),fault,"水箱模拟线程")

    def test_optimization_failures_release_busy_state(self):
        with patch("influence_api.load_plan",return_value=({},{})),patch("influence_api.options",return_value=[1]):
            for app,fault in self.faults():
                self.assert_recovered(app,app.influence,lambda:app.influence.start({},{}),fault,"晶格优化线程")
                self.assertIsNone(app.influence.owner)
                self.assertFalse(app.influence.stop.is_set())
