"""Check the serialized array orientation, exact cell support and integrity guards."""
from __future__ import annotations

import io
import json
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import dosegrid
import geometry
import settings as st
import study_job
import volume_export as volume


class VolumeTest(unittest.TestCase):
    def test_clipped(self):
        g=geometry.make_native([6,5,4],[.5,1.,1.5],[-82.,54.,-4.])
        region=dict(spacing_mm=[.8,1.5,1.],bounds_rel_mm=[[-1.2,.9],[-2.,2.],[-.125,.125]])
        grid=dosegrid.describe(g,region)
        self.assertEqual(grid["shape"],[3,3,1])
        result=dict(schema=study_job.SCHEMA,geometry=g,grid=grid,config=dict(engine="pair"),units="unit")
        with tempfile.TemporaryDirectory() as tmp:
            job=Path(tmp)
            a=np.arange(9,dtype="<f4").reshape(grid["shape"])
            a.tofile(job/"cpu.f32")
            (a*2).tofile(job/"gpu.f32")
            (a.astype("<f8")+1).tofile(job/study_job.MASS)
            hashes={p.name:st.sha(p) for p in job.iterdir()}
            receipt=dict(files={**hashes,"request.json":"x"})
            stream=io.BytesIO()
            volume.write_maps(stream,job,result,receipt)
            stream.seek(0)
            with np.load(stream,allow_pickle=False) as arrays:
                meta=json.loads(str(arrays["metadata"]))
                self.assertFalse(meta["full"])
                self.assertEqual(meta["direction"],g["direction"])
                self.assertEqual(meta["coordinates"],"LPS")
                for key,expected in [("dose_gpu",2*a),("dose_cpu",a),("mass_g",a+1)]:
                    np.testing.assert_array_equal(arrays[key],expected)
                x,y,z=g["center_mm"]
                np.testing.assert_allclose(arrays["x_edges_mm"]-x,[-1.2,-.4,.4,.9],rtol=0,atol=1e-12)
                np.testing.assert_allclose(arrays["x_centers_mm"]-x,[-.8,0,.65],rtol=0,atol=1e-12)
                np.testing.assert_allclose(arrays["y_centers_mm"]-y,[-1.25,.25,1.5],rtol=0,atol=1e-12)
                np.testing.assert_allclose(arrays["z_centers_mm"],[z],rtol=0,atol=1e-12)
                self.assertNotEqual(grid["first_center_mm"][2],z)
            (a*3).tofile(job/"gpu.f32")
            with self.assertRaises(ValueError):volume.write_maps(io.BytesIO(),job,result,receipt)

    def test_native(self):
        g=geometry.make_native([5,8,6],[.1,.2,3.],[0.,-300.,128.])
        grid=dosegrid.describe(g,dict(spacing_mm="native"))
        fields=volume.axes(dict(grid=grid,geometry=g))
        for i,key in enumerate("xyz"):
            np.testing.assert_allclose(fields[key+"_centers_mm"],g["first_center_mm"][i]+
                  g["spacing_mm"][i]*np.arange(g["shape"][i]),rtol=0,atol=1e-12)


if __name__=="__main__":unittest.main()
