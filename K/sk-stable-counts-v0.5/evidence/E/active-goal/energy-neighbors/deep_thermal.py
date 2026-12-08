"""Enclose the declared finite-temperature trial at energy .763."""
import csv
import math
from pathlib import Path
import numpy as np
from flint import arb as A
from thermal_refine import solver

here=Path(__file__).absolute().parent

def run(den):
    with (here/'high-thermal-trial.csv').open() as fp: rows=list(csv.DictReader(fp))
    assert len(rows)>=9
    beta=A(rows[0]['beta']);times=[A(0)]+[A(row['right']) for row in rows]
    masses=[A(row['gamma']) for row in rows]
    assert all(row['beta']==rows[0]['beta'] for row in rows)
    assert all(x<y for x,y in zip(masses,masses[1:])) and 0<masses[0]<masses[-1]<beta
    assert all(x<y for x,y in zip(times,times[1:])) and times[-1]<1
    widths=[b-a for a,b in zip(times,times[1:])]
    step=A(1)/den
    radii=[math.ceil(solver.up((c*v+10*v.sqrt())/step))+1 for c,v in zip(masses,widths)]
    sizes=np.cumsum([0]+radii)
    lo=np.empty(sizes[-1]+1);hi=np.empty_like(lo)
    for j in range(len(lo)):
        f=(1+(-2*beta*j*step).exp()).log()/beta
        lo[j],hi[j]=solver.down(f),solver.up(f)
    data=(lo,hi);sup=A(2).log()/beta
    for i in reversed(range(len(rows))):
        next_layer=(widths[i+1],masses[i+1]) if i+1<len(rows) else (A(1),beta)
        data,sup=solver.next_step(data,int(sizes[i]),radii[i],widths[i],masses[i],step,sup,next_layer)
    action=sum(c*(b*b-a*a)/4 for c,a,b in zip(masses,times,times[1:]))
    offset=beta*(beta*(1-times[-1])**2/4-action-A('.763'))
    low=beta*A(float(data[0][0]))+offset;upper=beta*A(float(data[1][0]))+offset
    print('.763',den,'trial brackets',solver.down(low),solver.up(upper),flush=True)
    assert A('.00356')<low<upper<A('.003567')
    assert low>A('.00355')
    return low,upper
if __name__=='__main__':
    for den in [800,1100]:run(den)
