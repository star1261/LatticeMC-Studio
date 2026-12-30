"""Synthetic paired-seed local screening checks."""
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy.stats import ttest_rel

sys.path.insert(0,str(Path(__file__).resolve().parent))
from large_compare import paired,site_summary


def screen(x,variants):
    reference={f"core/{i}":x for i in range(165)}
    reference["GTV"]=x
    candidate=dict(reference,**variants)
    regions={k:paired(v,candidate[k]) for k,v in reference.items()}
    return site_summary(regions,len(x),reference,candidate)


class LocalScreen(unittest.TestCase):
    def test_constant_differences_and_legacy_ratio(self):
        x=np.tile([2.,2.,2.,102.],4)
        result=screen(x,{"core/1":x+1,"core/2":x-1,"core/3":2*x,"GTV":x+1})
        self.assertEqual(result["paired_t_flagged"],["core/1","core/2"])
        self.assertEqual(result["bonferroni_flagged"],["core/3"])
        self.assertEqual(paired(x,2*x)["ci95"],[100.,100.])

    def test_two_sided_family_threshold(self):
        x=np.arange(10.,108.)
        noise=np.tile([-1.,1.],49)
        variants={f"core/{i}":x+noise+d for i,d in enumerate((-.4,-.3,.3,.4))}
        expected=[k for k,y in variants.items() if ttest_rel(y,x).pvalue<.05/165]
        self.assertEqual(expected,["core/0","core/3"])
        self.assertEqual(screen(x,variants)["paired_t_flagged"],expected)


if __name__=="__main__":
    unittest.main()
