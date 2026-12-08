"""Directed Fourier midpoint evaluation for the specific finite-temperature trials."""
import csv
import importlib.util
import math
from pathlib import Path

import numpy as np
from flint import arb as A

here=Path(__file__).absolute().parent
src=here.parent/'ground-lower'
spec=importlib.util.spec_from_file_location('folded_goe',src/'ground_midpoint.py')
solver=importlib.util.module_from_spec(spec)
spec.loader.exec_module(solver)

def run(row,den):
    e,b,q1,q2,q3,c1,c2,c3=map(A,[row[n] for n in (
        'e','beta','q1','q2','q3','mass1_scaled','mass2_scaled','mass3_scaled')])
    times=[A(0),q1,q2,q3]
    widths=[r-l for r,l in zip(times[1:],times)]
    cs=[c1,c2,c3]
    assert 0<c1<c2<c3<b and 0<q1<q2<q3<1
    h=A(1)/den
    radii=[math.ceil(solver.up((c*v+10*v.sqrt())/h))+1 for c,v in zip(cs,widths)]
    lengths=np.cumsum([0]+radii)
    lo=np.empty(lengths[-1]+1);hi=np.empty_like(lo)
    for j in range(len(lo)):
        val=(1+(-2*b*j*h).exp()).log()/b
        lo[j],hi[j]=solver.down(val),solver.up(val)
    data=(lo,hi);sup=A(2).log()/b
    for i in reversed(range(3)):
        # T_{b,1} f_b = f_b+b/2, which gives the same analytic strip bound.
        upcoming=(widths[i+1],cs[i+1]) if i<2 else (A(1),b)
        data,sup=solver.next_step(data,int(lengths[i]),radii[i],widths[i],cs[i],h,sup,upcoming)
    action=sum(c*(r*r-l*l)/4 for c,r,l in zip(cs,times[1:],times))
    offset=b*(b*(1-q3)**2/4-action-e)
    lo=A(float(data[0][0]))*b+offset
    hi=A(float(data[1][0]))*b+offset
    print(row['e'],den,'trial brackets',solver.down(lo),solver.up(hi),flush=True)
    assert (hi-lo)<A('.0000002')
    return lo,hi
if __name__=='__main__':
    with (src/'point-bounds.csv').open() as f:
        rows=[r for r in csv.DictReader(f) if r['mesh']=='350']
    assert len(rows)==2
    for row in rows:
        old_lo,old_hi=A(row['trial_lo']),A(row['trial_hi'])
        for den in [520,900]:
            lo,hi=run(row,den)
            assert lo>old_lo and hi<old_hi
            shifted=A('.02550' if row['e']=='.760' else '.01351')
            assert lo>shifted
