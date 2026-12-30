"""Research source programs, exact probabilities and emission receipts (CPU)."""
import unittest
import math
import beam_model as bm
import study_job


def beam(**opts):
    b=dict(bm.default(),mode="sweep",arcs=[["XZ",350,20,0,0,1],["XY",10,-180,-20,20,3]])
    b.update(opts)
    return b


def table(b):
    bm.validate(b)
    return bm.source_table(dict(beam=b,spheres=[dict(target=0,diameter_mm=10,beam_mm=None)]))


class Paths(unittest.TestCase):
    def test_exact_signed_expansion(self):
        b=beam(angular_weights=[[1,2,0,1],[3,1]],tilts=[[0,0],[-30,73]])
        self.assertEqual(table(b),b"10 10 1\n4 5 0\n0 350 5 0 0 1 0 0\n0 355 5 0 0 2 0 0\n"
                         b"0 5 5 0 0 1 0 0\n1 10 -90 -20 20 9 -30 73\n1 -80 -90 -20 20 3 -30 73\n")
        pieces=bm.compiled_arcs(b)
        self.assertEqual([(i,j) for i,j,row in pieces],[(0,0),(0,1),(0,3),(1,0),(1,1)])
        self.assertEqual(bm.sampling_bins(b),360)
        self.assertEqual(table(beam()),table(beam(angular_weights=[[],[4]],tilts=[[0,150],[0,0]])))
        # Scaling all intensities of just one arc preserves the whole program.
        self.assertEqual(table(beam(angular_weights=[[0,.5,.25],[1,.1]])),
                         table(beam(angular_weights=[[0,2,1],[10,1]])))
        self.assertEqual(table(beam(arcs=[["YZ",-355,-30,5,5,2]],angular_weights=[[0,1,2]])),
                         b"10 10 1\n3 2 0\n2 -5 -10 5 5 1\n2 -15 -10 5 5 2\n")

    def test_validation(self):
        bad=[None,False,[],[[]],[1,1],[[True],[]],[[0,0],[]],[[math.nan,1],[]],
             [[math.inf],[]],[[],[-1,2]],[[0]*32+[1],[]],[[1]*16,[1]*17],[[1.e-12,1],[]]]
        for p in bad:
            with self.subTest(p=p),self.assertRaises(ValueError):
                table(beam(angular_weights=p))
        for tilt in [True,[],[[-20,0]],[[0,0],[91,0]],[[0,False],[0,0]],[[0,0],[25,361]],
                     [[math.nan,2],[45,0]]]:
            with self.subTest(tilt=tilt),self.assertRaises(ValueError):
                table(beam(tilts=tilt))
        for name in ["angular_weights","tilts","misspelt"]:
            with self.assertRaises(ValueError):
                bm.validate({**bm.default(),name:[[1,2]]})
        self.assertEqual(len(bm.compiled_arcs(beam(angular_weights=[[1]*16,[1]*16]))),32)

    def test_counts_receipt(self):
        b=beam()
        n=bm.sampling_bins(b)
        counts=[int(k%6==0 or k>=72) for k in range(n)]
        header="angle_bin,photons\n"
        wire=(header+"".join(f"{k},{v}\n" for k,v in enumerate(counts))).encode()
        self.assertEqual(study_job.read_samples(wire,b,84),counts)
        for bad in [wire.replace(b"0,1\n",b"1,1\n",1),wire+b"144,0\n",wire[:-6],wire[2:],
                    wire.replace(b"0,1\n",b"0,-1\n",1),wire.replace(b"0,1\n1,0\n",b"0,0\n1,1\n",1)]:
            with self.assertRaises(ValueError):study_job.read_samples(bad,b,84)
        with self.assertRaises(ValueError):study_job.read_samples(wire,b,85)
        bm.check_samples(bm.default(),[10]*24,240)
        with self.assertRaises(ValueError):bm.check_samples(bm.default(),[11,9]+[10]*22,240)
        bm.check_samples(dict(bm.default(),mode="arc",count=2),[0,50],50)
        bm.check_samples(dict(bm.default(),mode="vectors",directions=[[1,0,0,1]]),[50],50)


if __name__=="__main__":unittest.main()
