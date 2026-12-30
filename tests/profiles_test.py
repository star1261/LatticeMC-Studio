"""Analytic dose fields with known extrema, slopes, uncertainty and coverage."""
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import study_profiles as profiles
import study_regions


def mesh(shape=(11,1,1),step=(1.,1.,1.),lo=(-.5,-.5,-.5)):
    g=dict(shape=list(shape),spacing_mm=list(step),
           bounds_rel_mm=[[x,x+n*d] for n,d,x in zip(shape,step,lo)])
    return g


def geometry(g=None,a=(0.,0.,0.),b=(10.,0.,0.),r=(2.,2.)):
    g=g or mesh()
    return profiles.path(g,study_regions.cell_axes(g)[1],a,b,*r)


class Profiles(unittest.TestCase):
    def setUp(self):
        self.field=np.array([10,8,7,5,4,3,1,2,6,8,12],dtype="<f4")
        self.start=np.array([40.,-3.,7.])
        self.grams=np.arange(1.,12.)
        self.batch=np.array([self.field*.5,self.field*1.5])*self.grams/6.

    def test_displaced_minimum_signed_gradient_and_fixed_ratio(self):
        info,path=geometry()
        q=profiles.sample(info,path,self.field,self.start,raw=self.batch,grams=self.grams,factor=6.)
        self.assertEqual((info["samples"],info["step_mm"]),(21,.5))
        self.assertEqual(q["peak_mean"],11.)
        self.assertEqual(q["mid"]["dose"],3.)
        self.assertEqual(q["valley"]["dose"],1.)
        self.assertEqual(q["valley"]["s_mm"],6.)
        self.assertEqual(q["valley"]["lps_mm"],[46.,-3.,7.])
        self.assertEqual(q["pvdr"],11.)
        self.assertEqual(q["gradient"]["slope"],4.)
        self.assertAlmostEqual(q["error"]["peak"],5.5)
        self.assertAlmostEqual(q["error"]["valley"],.5)
        self.assertAlmostEqual(q["error"]["slope"],2.)
        self.assertAlmostEqual(q["error"]["pvdr"],0.)
        rev=geometry(a=(10.,0.,0.),b=(0.,0.,0.))
        t=profiles.sample(*rev,self.field,self.start)
        self.assertEqual(t["valley"]["lps_mm"],q["valley"]["lps_mm"])
        self.assertEqual(t["gradient"]["slope"],-4.)
        self.assertEqual(t["pvdr"],q["pvdr"])
        self.assertIsNone(t["error"])
        self.assertEqual(t["uncertainty"],"no_blocks")

    def test_missing_one_even_off_peak_is_not_full_uncertainty(self):
        for k in [0,2,6,10]:
            keep=np.delete(np.arange(11),k)
            q=profiles.sample(*geometry(),self.field,self.start,grams=self.grams,
                              index=keep,raw=self.batch[:,keep],factor=6.)
            self.assertEqual(q["pvdr"],11.)
            self.assertIsNone(q["error"])
            self.assertEqual(q["uncertainty"],"missing_voxels")

    def test_zero_outside_tangent_coarse(self):
        z=self.field.copy()
        z[6]=0.
        q=profiles.sample(*geometry(),z,self.start)
        self.assertEqual(q["reason"],"zero_valley")
        self.assertEqual(q["valley"]["dose"],0.)
        self.assertIsNone(q["pvdr"])
        for g,reason in [(geometry(b=(10.5,0,0)),"outside"),(geometry(r=(3.,7.)),"touching"),
                         (geometry(r=(5.1,4.8)),"no_sample"),
                         (geometry(g=mesh((1,1,1),(12.,1.,1.))),"coarse")]:
            info,path=g
            q=profiles.sample(info,path,z,self.start)
            self.assertIsNone(q["pvdr"])
            self.assertEqual(q["reason"],reason)
            if reason=="outside":self.assertEqual(q["dose"],[])

    def test_clipped_last_cell_and_anisotropic_oblique_field(self):
        spec=mesh((5,4,6),(3.,1.,2.),(-5.,8.,14.))
        spec["bounds_rel_mm"][0][1]=7.5
        _,axes=study_regions.cell_axes(spec)
        x,y,z=np.meshgrid(*axes,indexing="ij")
        f=5.+x*.25+y*2.+z
        samples=np.array([[-3.5,8.5,15],[1.,10.,19],[6.9,11.4,22.5],[7.25,11.5,25]])
        idx,w=profiles.points(spec,axes,samples)
        np.testing.assert_allclose(w.sum(axis=1),1.)
        np.testing.assert_allclose((f.ravel()[idx]*w).sum(axis=1),5.+samples@[.25,2.,1.])
        info,path=geometry(spec,samples[0],samples[-1],r=(2.,1.))
        q=profiles.sample(info,path,f.ravel(),np.zeros(3))
        self.assertEqual(info["samples"],11)
        expected=(f[-1,-1,-1]-f[0,0,0])/info["length_mm"]
        self.assertAlmostEqual(q["gradient"]["slope"],expected)
        self.assertEqual(q["mid"]["lps_mm"],((samples[0]+samples[-1])*.5).tolist())
        with self.assertRaises(ValueError):profiles.points(spec,axes,[[7.5,10,21]])

    def test_plateau_ties_avoid_arbitrary_first_valley(self):
        q=profiles.sample(*geometry(),np.ones(11),self.start)
        self.assertEqual(q["pvdr"],1.)
        self.assertEqual(q["valley"]["s_mm"],5.)
        self.assertEqual(q["peak_a"]["s_mm"],0.)
        self.assertEqual(q["peak_b"]["s_mm"],10.)


if __name__=="__main__":unittest.main()
