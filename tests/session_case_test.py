"""The resident cache may reuse derived values, never unverified inputs."""
import hashlib
import os
from pathlib import Path
import sys
import tempfile
from types import ModuleType
import unittest
from unittest.mock import patch

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent),str(HERE)]
import settings as st
import anatomy, calibration, integration_density, longjob, measure, records, structures
if os.name=="nt":
    with patch.dict(sys.modules,{"fcntl":ModuleType("fcntl")}):
        import transport as tr
else:
    import transport as tr


class ResidentProofTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        scratch=tempfile.TemporaryDirectory()
        cls.addClassCleanup(scratch.cleanup)
        cls.case=integration_density.prepare(Path(scratch.name),"mixed")
        cls.cases=cls.case.parent
        cls.cfg=st.validated(dict(st.example(cls.cases,cls.case.name),packets=350,
            engine="gpu",flight="grouped",adaptive=False,save_grid=True,
            scoring=dict(grid=dict(spacing_mm="native"),storage="full")),cls.cases)
        cls.version=dict(case_digest=st.sha(cls.case/"case.json"),
                         input_digest=hashlib.sha256(st.canonical(cls.cfg)).hexdigest())

    def reject_changes(self,paths,verify):
        for path in paths:
            with self.subTest(file=path.name):
                info=path.stat()
                original=path.read_bytes()
                def write(data):
                    path.write_bytes(data)
                    os.utime(path,ns=(info.st_atime_ns,info.st_mtime_ns))
                try:
                    index=len(original)//2
                    changed=bytearray(original)
                    changed[index]^=1
                    write(changed)
                    with self.assertRaises((ValueError,tr.Problem)):
                        verify()
                finally:
                    write(original)
                verify()

    def test_windows_uses_content_not_timestamps(self):
        proof=longjob._SessionCase()
        def verify():
            proof.verify(self.cases,self.cfg,self.version)
        # Mock.call_args would keep the mapped HU file open on Windows.
        calls=0
        discretize=calibration.discretize
        def count_calls(*args,**kwargs):
            nonlocal calls
            calls+=1
            return discretize(*args,**kwargs)
        with patch.object(calibration,"discretize",count_calls):
            verify()
            self.assertIsNotNone(proof.bound)
            self.assertGreater(calls,0)
            count=calls
            meta=st.read(self.case/"case.json")
            masks=[structures.path(self.case,x["index"]) for x in meta["structures"]["items"]]
            self.assertGreater(len(masks),1)
            files=[self.case/k for k in (*anatomy.FILES,*calibration.FILES,"case.json")]
            self.reject_changes(files+masks,verify)
            self.assertEqual(calls,count)
            longjob._SessionCase().verify(self.cases,self.cfg,self.version)
            self.assertEqual(calls,count*2)

    def test_failed_binding_and_changed_request(self):
        proof=longjob._SessionCase()
        with patch.object(measure,"checked_case",side_effect=ValueError("invalid")):
            with self.assertRaises(ValueError):
                proof.verify(self.cases,self.cfg,self.version)
        self.assertIsNone(proof.bound)
        proof.verify(self.cases,self.cfg,self.version)
        with self.assertRaises(ValueError):
            proof.verify(self.cases,dict(self.cfg,seed=self.cfg["seed"]+1),self.version)
        with self.assertRaises(ValueError):
            proof.verify(self.cases,self.cfg,dict(self.version,input_digest="a"*64))
        path=self.case/"case.json"
        original=path.read_bytes()
        try:
            path.write_bytes(original+b" ")
            with self.assertRaises(ValueError):
                proof.verify(self.cases,self.cfg,dict(self.version,case_digest=st.sha(path)))
        finally:
            path.write_bytes(original)
        proof.verify(self.cases,self.cfg,self.version)

    def test_worker_reuses_only_identical_verified_bytes(self):
        proof=tr._SessionMedia()
        def verify():
            return tr.material_map(self.cases,self.cfg,media=proof)
        with patch.object(calibration,"transport_inputs",wraps=calibration.transport_inputs) as read:
            original=verify()
            self.assertEqual(original,tr.material_map(self.cases,self.cfg))
            self.assertIs(original[1],verify()[1])
            files=[self.case/k for k in (*calibration.FILES,"ct-material.u8","gtv.bits")]
            self.reject_changes(files,verify)
            self.assertEqual(read.call_count,2)
            self.assertEqual(original,tr.material_map(self.cases,self.cfg,media=tr._SessionMedia()))
            self.assertEqual(read.call_count,3)
        self.assertIsInstance(original[1],bytes)
        bad=bytearray(original[1])
        bad[0]^=1
        first=tr._SessionMedia()
        with patch.object(calibration,"transport_inputs",return_value=(bytes(bad),original[3])):
            with self.assertRaises(tr.Problem):
                tr.material_map(self.cases,self.cfg,media=first)
        self.assertIsNone(first.bound)

    def test_compute_manifest_is_exact_projection_of_receipt(self):
        all_files=records.provenance()["components"]
        compute=records.provenance(compute_only=True)["components"]
        self.assertEqual({k:v for k,v in all_files.items() if not k.startswith(("ui/","research/"))},compute)
        self.assertLess(len(compute),len(all_files))
        for path in ("transport.py","calibration.py","src/main.cc","src/OpticalIntegral.cuh","src/PoissonInverse.cuh"):
            self.assertIn(path,compute)

if __name__=="__main__":
    unittest.main()
