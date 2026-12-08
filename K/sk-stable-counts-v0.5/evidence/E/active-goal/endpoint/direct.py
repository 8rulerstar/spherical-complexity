"""Independent floating-point evaluation of the finite-temperature trial."""
from pathlib import Path
import csv
import math
import numpy as np
from scipy.ndimage import gaussian_filter1d

P=Path(__file__).resolve().parent


def pressure(beta):
    dx=.0025
    x=np.arange(-8000,8001)*dx
    f=np.logaddexp(beta*x,-beta*x)/beta
    for variance,m in [(1-.909,3.549),(.909-.558,1.17),(.558,.367)]:
        sd=math.sqrt(variance)
        radius=math.ceil(11*sd/dx)
        f=np.log(gaussian_filter1d(np.exp(m*f),sd/dx,radius=radius,
                                   mode='nearest'))/m
        f=f[radius:-radius]
    cost=(.367*.558**2+1.17*(.909**2-.558**2)+3.549*(1-.909**2))/4
    return beta*(f[len(f)//2]-cost)


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Assertions required')
    with (P/'pressure.csv').open() as f: rows=list(csv.DictReader(f))
    assert len(rows)==15
    with (P/'direct.csv').open('w') as f:
        w=csv.writer(f);w.writerow(('beta','direct_pressure','lower_margin','upper_margin'))
        for r in rows:
            b=int(r['beta']); v=pressure(b)
            lo=float(r['trial_pressure_lo']); hi=float(r['trial_pressure_hi'])
            assert lo<v<hi
            w.writerow((b,v,v-lo,hi-v))
            print(b,v,'inside',lo,hi)
