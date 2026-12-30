"""Synthetic scanner curves only. No patient data or external calibration."""
from pathlib import Path
import json
import math
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import anatomy
import calibration as cal
from rect.nav import density_geometry as indexed
import settings as st
import synthetic_rois as demo


class Calibration(unittest.TestCase):
    def setUp(self):
        folder=tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root=Path(folder.name)
        self.csv=self.root/"example.csv"
        self.csv.write_text("HU,density_g_cm3\n-1024,0.00120479\n-850,.09\n-300,.83\n"
                            "0,1\n300,1.24\n3000,2.55\n",encoding="utf-8-sig")

    def test_file_validation(self):
        data=cal.read_csv(self.csv,.01)
        self.assertEqual(data["source_sha256"],st.sha(self.csv))
        self.assertEqual(data["points"][2],[-300.,.83])
        for text in ["HU,density_g_cm3\n0,1", "HU,density_g_cm3\n0,1\n0,1.5",
                     "HU,density_g_cm3\n0,1\n1,.5", "HU,density_g_cm3\n0,NaN\n1,2",
                     "HU,density_g_cm3\n-1,0\n1,3", "HU,density_g_cm3\n-1,1\ninf,3",
                     "x,y\n1,2\n3,4", "HU,density_g_cm3\n1,2,3\n3,4"]:
            self.csv.write_text(text,encoding="utf8")
            with self.assertRaises(ValueError):
                cal.read_csv(self.csv,.1)

    def test_composition_and_mass(self):
        hu=np.array([-9.25,-5.,-3.,-1.25,.75,2.],dtype="<f4")
        tissue=anatomy.INDEX[np.searchsorted(anatomy.CUTS,hu,side="right")]
        knots=[[-10.,.92],[0.,.96],[10.,.99]]
        curve=dict(points=knots,width_g_cm3=.1)
        ids,model=cal.discretize(hu,tissue,curve)
        table=model["table"]
        self.assertEqual(len(table),7)
        self.assertEqual(len(np.unique(ids)),2)
        desired=np.interp(hu,*np.asarray(knots).T)
        used=np.array([table[i]["density"] for i in ids])
        self.assertGreater(model["max_abs_g_cm3"],0)
        self.assertLess(model["max_abs_g_cm3"],.1)
        self.assertAlmostEqual(model["max_abs_g_cm3"],np.abs(used-desired).max())
        self.assertAlmostEqual(model["mean_abs_g_cm3"],np.abs(used-desired).mean())
        for code in np.unique(tissue):
            selected=tissue==code
            self.assertAlmostEqual(used[selected].sum(),desired[selected].sum(),places=13)
            self.assertEqual({table[i]["tissue"] for i in ids[selected]},{code})
        self.assertEqual(model["effective_density_sum"],model["requested_density_sum"])
        self.assertEqual(cal.table_text(model).splitlines()[0],b"7")

    def test_large_uniform_and_fractional_hu(self):
        curve=dict(points=[[-500.,.2],[-300.25,.3],[-200.,.4]],width_g_cm3=.01)
        hu=np.full((197,131,43),-300.25,dtype="<f4")
        ids,model=cal.discretize(hu,np.full_like(hu,2,dtype=np.uint8),curve)
        self.assertTrue(np.all(ids==2))
        self.assertEqual(len(model["table"]),5)
        self.assertEqual(model["max_abs_g_cm3"],0.)
        self.assertAlmostEqual(model["requested_density_sum"]/hu.size,.3,places=15)

    def test_does_not_guess_outside_calibration(self):
        hu=np.array([-1024.,3001.],dtype="<f4")
        with self.assertRaisesRegex(ValueError,"未外推"):
            cal.discretize(hu,np.array([0,4],dtype=np.uint8),cal.read_csv(self.csv,.01))
        for value in [-.1,0,None,math.inf,float("nan"),True]:
            with self.assertRaises(ValueError):
                cal.read_csv(self.csv,value)

    def test_no_wrap_when_too_many_indices(self):
        hu=np.arange(300,dtype="<f4")
        with self.assertRaisesRegex(ValueError,"256"):
            cal.discretize(hu,np.full_like(hu,3,dtype=np.uint8),cal.read_csv(self.csv,.0001))

    def test_original_masks_and_tampering(self):
        source=demo.create(self.root/"sample")
        plain=self.root/"unmodified"
        calibrated=self.root/"calibrated"
        anatomy.extract(**source,destination=plain)
        anatomy.extract(**source,destination=calibrated,calibration_csv=self.csv,density_width=.8)
        info=anatomy.verify(calibrated)
        data=info["calibration"]
        self.assertGreater(data["max_abs_g_cm3"],0)
        self.assertTrue(math.isclose(data["requested_density_sum"],data["effective_density_sum"],
                                     rel_tol=1.e-12))
        self.assertNotIn("calibration",anatomy.verify(plain))
        for file in ["ct-material.u8","gtv.bits","scan.i16",*(p.name for p in plain.glob("roi-*.bits"))]:
            self.assertEqual(st.sha(plain/file),st.sha(calibrated/file))
        for name in cal.FILES:
            file=calibrated/name
            original=file.read_bytes()
            file.write_bytes(bytes([original[0]^1])+original[1:])
            with self.assertRaisesRegex(ValueError,"标定"):
                anatomy.verify(calibrated)
            file.write_bytes(original)
        self.assertEqual(anatomy.verify(calibrated),info)
        with self.assertRaisesRegex(ValueError,"原生 CT"):
            anatomy.extract(destination=self.root/"legacy",image=source["image"],
                            reference=source["reference"],landmarks=source["landmarks"],pitch=1,
                            calibration_csv=self.csv,density_width=.1)

    def test_outer_surface_protection(self):
        for axis in range(3):
            dims=[7]*3
            dims[axis]=9
            spacing=[2.]*3
            g=dict(shape=dims,spacing_mm=spacing)
            self.assertTrue(indexed.needs_v3(g))
            values=json.loads(indexed.geometry_bytes(bytes(math.prod(dims)),dims,spacing,5))
            for i,letter in enumerate("xyz"):
                edges=values["universes"][1][letter]
                self.assertEqual(edges[0],-dims[i]*spacing[i]/20)
                self.assertEqual(edges[-1],dims[i]*spacing[i]/20)
        for dims,pitch in (([61,45,39],[6.,8.,10.]),([512,256,256],[.1]*3)):
            self.assertFalse(indexed.needs_v3(dict(shape=dims,spacing_mm=pitch)))

    def test_transport_rejects_wrong_tissue_and_counts(self):
        hu=np.array([-980.,-600.,80.,82.,400.],dtype="<f4")
        tissue=np.array([0,2,3,3,4],dtype="u1")
        info=cal.save(self.root,hu,tissue,cal.read_csv(self.csv,.1))
        ids,table=cal.transport_inputs(self.root,info,tissue.tobytes())
        self.assertEqual(ids,(self.root/cal.MEDIUM_FILE).read_bytes())
        self.assertEqual(table,(self.root/cal.TABLE_FILE).read_bytes())
        with self.assertRaisesRegex(ValueError,"组织编号"):
            cal.transport_inputs(self.root,info,bytes([1,2,3,3,4]))
        info["table"][0]["voxels"]+=1
        with self.assertRaisesRegex(ValueError,"体素计数"):
            cal.transport_inputs(self.root,info,tissue.tobytes())

    def test_voxel_mass_uses_calibrated_density(self):
        import measure
        import geometry as geo
        g=geo.make_native([7,5,4],[.1,.25,.4],[31.7,-19.25,62.3])
        shape=tuple(g["shape"])
        hu=np.zeros(shape,dtype="<f4")
        hu[3:]=250.
        grid=np.full(shape,3,dtype="u1")
        curve=cal.read_csv(self.csv,.05)
        model=cal.save(self.root,hu,grid,curve)
        st.write(self.root/"case.json",dict(calibration=model))
        rho=measure.Density(grid,self.root)
        expected=np.where(hu<100.,1.,1.2)
        np.testing.assert_allclose(rho[:],expected)
        mask=hu>0.
        dose=np.ones(shape,dtype="<f4")
        totals,gtv,sites=measure.energy_from_dose(dose,grid,mask,[(None,~mask)],.01,g,rho)
        np.testing.assert_allclose(rho.by_tissue(totals),[0,0,0,expected.sum(),0])
        self.assertAlmostEqual(gtv,1.2*4*5*4)
        self.assertAlmostEqual(sites[0],3*5*4)
        self.assertNotAlmostEqual(totals.sum(),1.03*hu.size)

    def test_indexed_geometry(self):
        for count,shape,spacing in indexed.FIXTURES:
            units=json.loads(indexed.fixture(count,shape,spacing))["universes"]
            self.assertEqual(len(units),count+2)
            # The file contains the exterior flag. ORANGE adds its own
            # runtime bit when constructing the corresponding volume.
            self.assertEqual(units[0]["volumes"][0]["flags"],0x5f11)
            self.assertEqual(units[1]["daughters"],[i%count+2 for i in range(math.prod(shape))])
            for i,name in enumerate(indexed.volumes(count)):
                self.assertEqual(units[i+2]["volume_labels"][1],name)
        with self.assertRaises(ValueError):
            indexed.geometry_bytes(bytes([9])*27,(3,3,3),(1,1,1),9)
        with self.assertRaises(ValueError):
            indexed.volumes(257)


if __name__=="__main__":
    unittest.main()
