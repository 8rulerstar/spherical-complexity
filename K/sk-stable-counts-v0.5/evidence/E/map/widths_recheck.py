"""Independent high-precision entropy integrals for endpoint widths."""
from pathlib import Path
from mpmath import mp
import csv
mp.dps=49
here=Path(__file__).absolute().parent
def exponential_family(k,a):
    z=mp.sqrt(mp.pi/(2*a))*mp.exp(k*k/(2*a))*mp.erfc(-k/mp.sqrt(2*a))
    m=(k+1/z)/a
    return z,m,(1+k*m)/a-m*m
def entropy_score(e,k,a):
    norm,m,v=exponential_family(k,a)
    # Independent integral for the entropy-minus-variance term.
    def integrand(x):
        logp=k*x-a*x*x/2-mp.log(norm)
        return mp.exp(logp)*(-logp-(x-m)**2/2)
    return mp.log(2)-mp.log(2*mp.pi)/2-e*e+mp.quad(integrand,[0,m,mp.inf])
for r in csv.DictReader((here/'widths.csv').open()):
    e=mp.mpf(r['e_hi']);m=2*e;v=2-m
    k0=mp.findroot(lambda k:exponential_family(k,1)[1]-m,1)
    k,a=mp.findroot(lambda k,a:(exponential_family(k,a)[1]-m,exponential_family(k,a)[2]-v),(1,1))
    gap=entropy_score(e,k0,1)-entropy_score(e,k,a)
    assert mp.mpf(r['gap_at_right_lo'])<gap<mp.mpf(r['gap_at_right_hi'])
    print(r['e_hi'],mp.nstr(gap,35))
