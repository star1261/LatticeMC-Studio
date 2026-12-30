"""Offline independent checks of the device count certificate.
Rational bounds are intentionally wider than the worst double rounding errors.
The original rounded exp(-mu) is used in both branches, never approximated."""
from pathlib import Path
from fractions import Fraction as Q
import math,hashlib,json,re,sys
lab=Path(__file__).resolve().parents[2]
def prove():
    assert __debug__
    # G_k has nonnegative coefficients and G'_k=G_{k-1}<=G_k on x>=0.
    # h <= 1/32. exp(|h|) <= 1/(1-|h|). Taylor remainder divided by
    # G_k(center) is at most (1/32)^4 * (32/31) / 24.
    h=Q(1,32); rem=h**4/(24*(1-h))
    u=Q(1,2**53)
    # Upper bound for 256 correctly rounded operations on positive series.
    # Covers at most 34 divisions, 34 multiplications, 34 additions per
    # series plus evaluation, scaling and comparisons. Terms use separate
    # upper bounds when the Taylor stencil alternates signs.
    g=256*u/(1-256*u)
    assert rem + 8*g < Q(1,2**24)
    assert 8*g < Q(1,2**40)
    # G_{k+1} bounds all G_j in the certificate, including the lower
    # neighbor. The final error budget uses 2^-23 times that *scaled*
    # entry, plus an additive 2^-40. Underflow in the old nonnegative
    # recurrence at very small mu contributes <= 3*2^-1022 per term in
    # absolute error for mu <= 1. At mu > 1, terms through k=33 are normal
    # for an exp base >= 2^-16. Keep the guard in the production formula.
    assert float(math.exp(-8))>2**-16
    assert Q(1,math.factorial(34)*2**16) > Q(1,2**1022)
    peak=Q(0); entries=0; lo=1; hi=0; edges=0
    for i in range(128):
        x=Q(2*i+1,32)
        for v in (x-h,x+h):
            assert 0<=v<=8 and abs(v-x)==h
            edges+=1
        term=Q(1);s=Q(0);t=1.;d=0.
        for k in range(35):
            if k:
                term*=x/k
                t*=float(x)/k
            s+=term;d+=t
            delta=abs(Q(d)-s)/s
            assert delta<=g
            peak=max(peak,delta); entries+=1
            if k==0:lo=min(lo,d)
            hi=max(hi,d)
    assert entries==4480 and 0<lo<=hi<4096
    assert 32+6<40 and 32+1<35
    return dict(knots=128,edges=edges,certified_entries=entries,max_relative_error=float(peak),
           remainder_bound=float(rem),guard_relative=2.**-23,guard_absolute=2.**-40,
           rounding_budget=float(8*g),candidate_min=0,candidate_max=32,returned_max=33)
if __name__=='__main__':
    data=prove()
    code=lab/'src/PoissonInverse.cuh'
    data['sha256']=hashlib.sha256(code.read_bytes()).hexdigest()
    text=code.read_text()
    for marker in ['nf=128,nu=1024,nk=40','double(i)+.5)/16.','0x1p-23,base*v6,0x1p-40','while (k<32','mu<8.','base>=0x1p-16']:
        assert marker in text
    print(data)
