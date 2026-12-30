"""Exercise the local study route without touching patient data or the GPU."""
from contextlib import contextmanager
import json
from pathlib import Path
import sys
import threading
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch
from urllib.request import Request, build_opener, ProxyHandler
from urllib.error import HTTPError

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
import lattice_analysis
import server

KEY="20261226-091010-abcdefff"


@contextmanager
def local(completed):
    app=SimpleNamespace(completed=completed,cases=HERE,tick=lambda:None)
    with server.LocalServer(app) as service:
        worker=threading.Thread(target=service.serve_forever,kwargs={"poll_interval":.025},daemon=True)
        worker.start()
        try:
            yield service
        finally:
            service.shutdown()
            worker.join(2)


class WebLattice(unittest.TestCase):
    def setUp(self):
        self.completed=Mock(return_value=HERE)
        ctx=local(self.completed)
        self.s=ctx.__enter__()
        self.addCleanup(ctx.__exit__,None,None,None)
        self.open=build_opener(ProxyHandler({})).open

    def post(self,obj,*,ajax=True,origin=True):
        h={"Content-Type":"application/json"}
        if origin:h["Origin"]=self.s.origin
        if ajax:h["X-Lattice"]="1"
        request=Request(self.s.url+"api/lattice",headers=h,
                        data=json.dumps(obj).encode("utf-8"))
        with self.open(request,timeout=5) as r:
            return json.load(r)

    @patch.object(lattice_analysis,"analyze")
    def test_shell_no_eager_simulation(self,analyze):
        with self.open(self.s.url+"results/"+KEY+"/lattice.html",timeout=5) as r:
            self.assertEqual(r.headers["Cache-Control"],"no-store")
            self.assertEqual(r.headers.get_content_type(),"text/html")
            self.assertIn("connect-src 'self'",r.headers["Content-Security-Policy"])
            self.assertIn("api/lattice",r.read().decode("utf-8"))
        self.completed.assert_called_once_with(KEY)
        analyze.assert_not_called()

    @patch.object(lattice_analysis,"profile_csv",return_value="x,y\n")
    @patch.object(lattice_analysis,"analyze",return_value={"pairs":[]})
    def test_result(self,analyze,export):
        self.assertEqual(self.post({"id":KEY}),{"result":{"pairs":[]},"csv":"x,y\n"})
        self.completed.assert_called_once_with(KEY)
        analyze.assert_called_once_with(HERE)
        export.assert_called_once_with({"pairs":[]})

    @patch.object(lattice_analysis,"analyze")
    def test_request_and_finished_job_only(self,analyze):
        for obj,flags,code in (({"id":KEY,"path":"."},{},400),({"id":1},{},400),
                               ({"id":"invalid"},{},400),({"id":KEY},{"ajax":False},403),
                               ({"id":KEY},{"origin":False},403)):
            with self.assertRaises(HTTPError) as e:self.post(obj,**flags)
            self.assertEqual(e.exception.code,code)
            e.exception.close()
        self.completed.assert_not_called()
        self.completed.side_effect=ValueError("任务尚未完成或记录不存在。")
        with self.assertRaises(HTTPError) as e:self.post({"id":KEY})
        self.assertEqual(e.exception.code,400)
        e.exception.close()
        analyze.assert_not_called()


if __name__=="__main__":unittest.main()
