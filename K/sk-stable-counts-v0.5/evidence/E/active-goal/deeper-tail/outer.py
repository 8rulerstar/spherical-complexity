"""Certify uniformly negative conditional partner count for very high overlap."""
import sys
from pathlib import Path
from fractions import Fraction as F
import numpy as np
from flint import arb as A
base=Path(__file__).parents[1]/'deep-cover'
sys.path.insert(0,str(base))
from cover import run,bound
import independent as check
def analytic():
    f=A('.00001')
    m=A('1.51');v=A('.5369999999997');start=A('.055')
    fieldmin=(1-2*f)*start-2*f*7*(1+A('.139')*(m-start)/v)
    gap=fieldmin+start-A('.06')
    ent=-f*f.log()-(1-f)*(1-f).log()
    assert gap>A('.049') and ent<gap**2/8 and ent<A('.03')**2/2
    return ent,fieldmin
def main():
    st,ed=F('.00001'),F('.006')
    boxes=run(st,ed,-.00001)
    assert len(boxes)==3196
    secondary=max(float(check.at(s[:6])[1]) for s in boxes)
    assert secondary<0
    witness=check.at((.006,.006,1.32,1.32,.095,.095))
    # Stronger negative bound, with the same underlying moment estimator.
    assert witness[0]>A('-.0015')
    print('positive f through .00001: entropy, minimum conditional unaligned field',*analytic())
    print('remaining rational endpoints',st,ed,'leaves',len(boxes),'primary max',max(z[-1] for z in boxes),'alternate max',secondary)
    print('tightened bound -.0015 on same estimator fails, fixed witness',*witness)
    np.savetxt('original-tail.csv',boxes,delimiter=',',fmt='%.17g',header='f_lo,f_hi,r_lo,r_hi,t_lo,t_hi,upper')
if __name__=='__main__':main()
