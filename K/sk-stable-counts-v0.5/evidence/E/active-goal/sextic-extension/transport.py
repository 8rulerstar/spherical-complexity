"""Control the middle rate under short upward transport despite nearly singular Gram data."""
from pathlib import Path
import sys
from flint import arb as A

here=Path(__file__).parent
sys.path.insert(0,str(here.parent/'deeper-gate'/'polynomial'))
import single
l,_,normal,var,J,_=single.checked()
r=var.sqrt()
boxes=512
width=(single.L-single.b)/boxes
peak=A(0)
for i in range(boxes):
    z=(single.b+i*width).union(single.b+(i+1)*width)
    peak=max(peak,(r*single.power(z,l).exp()/normal).upper())
assert peak<A('.6')
residual=1/(48*peak**2)
Q=1-A('.994')**2
# K=x²/Q≤1, |B|≤1, |x|≤√Q, 1-K ≥ residual by two-centre quantization.
max_derivative=r/Q.sqrt()+(A('1.52')+abs(single.a)+4*r/Q.sqrt())/residual**2
shift=A('1e-14')
def within_middle(budget):
    return max_derivative*shift<A(budget)
assert within_middle('1e-10') and not within_middle('1e-14')
terminal_gap=A('.00167852327')-A('.001649987291')
assert terminal_gap>shift*(A('.35')+A('.7581'))+shift**2
print('512 density cells; standardized density ceiling',peak,'quantization floor',residual)
print('middle derivative ceiling',max_derivative,'margin spent',max_derivative*shift)
print('same transport test at tolerance 1e-14 rejected')
sys.path.insert(0,str(here.parent/'polynomial-center'))
sys.argv.append('onepercent')
import cover
cover.mean=single.m.union(single.m+shift)
cover.C=cover.coeffs(cover.moments(32),32)
cover.outer()
assert cover.inner(cover.C)
