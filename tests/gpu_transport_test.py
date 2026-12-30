"""CPU-only checks for the GPU quotient constants and isolated guard builds."""
from fractions import Fraction
import math
from pathlib import Path
import re
import struct
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

ROOT=Path(__file__).resolve().parents[1]
HERE=ROOT/"tests/gpu_transport"


class GroupedTransport(unittest.TestCase):
    def setUp(self):
        self.code=(ROOT/"src/UrbanLoss.hh").read_text(encoding="utf8")
        raw=self.code.split("urban_inv_pair[96]={",1)[1].split("};",1)[0]
        self.pairs=[tuple(map(float.fromhex,row)) for row in
                    re.findall(r"\{(-?0x[\da-f.]+p[-+]\d+),\s*(-?0x[\da-f.]+p[-+]\d+)\}",raw)]
        self.assertEqual(len(self.pairs),96)

    @unittest.skipUnless((Path(__file__).resolve().parents[1] / "docs" / "实测数据").is_dir(),
                         "External benchmark archive is not bundled with the source distribution")
    def test_released_transport_and_research_receipts(self):
        r=subprocess.run([sys.executable,"-B","-X","utf8",str(HERE/"verify.py")],
                         capture_output=True,text=True,encoding="utf8",timeout=45)
        self.assertEqual(r.returncode,0,r.stderr)
        self.assertIn("100900800 matched histories",r.stdout)
        self.assertIn("Synthetic only",r.stdout)

    def test_residuals(self):
        # Generate real reciprocals as exact rationals, never via a second
        # binary64 subtraction. In particular, d=3 needs a nonzero low term.
        for d,(hi,lo) in enumerate(self.pairs,start=1):
            real=Fraction(1,d)
            self.assertEqual(hi.hex(),float(real).hex())
            self.assertEqual(lo.hex(),float(real-Fraction.from_float(hi)).hex())
        self.assertIn("if (!(mu>=0x1p-500 && mu<16.)) return mu/(j+1.);",self.code)
        self.assertIn("return __fma_rn(mu,inv.hi,__dmul_rn(mu,inv.lo));",self.code)
        self.assertIn("for(int j=0;j<96;++j)",self.code)

    def test_rounding_near_exponent_changes(self):
        # All numerators are representable. Use rational rounding as an
        # independent oracle for the final fused multiply-add.
        for d,(hi,lo) in enumerate(self.pairs,start=1):
            for k in (-500,-91,-2,0,1,2,3,4):
                x=math.ldexp(1.,k)
                for x0 in (math.nextafter(x,0.),x,math.nextafter(x,math.inf)):
                    if not 2.**-500<=x0<16.:
                        continue
                    exact=Fraction.from_float(x0)
                    prod=exact*Fraction.from_float(hi)
                    value=float(prod+Fraction.from_float(x0*lo))
                    self.assertEqual(struct.pack("d",value),struct.pack("d",float(exact/d)))
                    if hasattr(math,"fma"):
                        self.assertEqual(math.fma(x0,hi,x0*lo).hex(),value.hex())

    def test_functor_and_diagnostics(self):
        action=(ROOT/"src/urban_action.cu").read_text(encoding="utf8")
        self.assertIn("static_assert(!std::is_reference_v<decltype(Loss::calc_eloss)>);",action)
        self.assertIn("if(lanes_->grouped) launch_loss(GroupedFluctuate{calc_});",action)
        with TemporaryDirectory() as tmp:
            temp=Path(tmp)/"diagnostic"
            cmd=[sys.executable,"-B",str(HERE/"probe.py"),str(temp)]
            subprocess.run(cmd,check=True,capture_output=True)
            for f,marker in (("Woodcock.cuh","__ballot_sync(flight_mask,valid && named)"),
                             ("GroupedFlight.cuh","Unconsumed final ticket"),
                             ("GroupedSchedule.hh","unsigned ticket[")):
                self.assertIn(marker,(temp/"src"/f).read_text(encoding="utf8"))
                self.assertNotIn(marker,(ROOT/"src"/f).read_text(encoding="utf8"))
            self.assertNotEqual(subprocess.run(cmd,capture_output=True).returncode,0)


if __name__=="__main__":unittest.main()
