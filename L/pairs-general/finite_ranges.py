"""Archive the finite bivariate contact checks for degrees 4 through 11."""
import csv
from fractions import Fraction as F
from pathlib import Path
from time import perf_counter
from bicert import I,UNIT,log_pos,numerator,cover,Failed
from obstruction import direct
from fixed import atanh_ratio

def outer_point(p,u,q):
    x=q*q;t=q**(p-2)
    h=1+u*t; a=1+u
    w=2/(1+x);b=u*(1-t)/(1-x);z=p*u*t/(1+x*t)
    y=(2+u)/(2*(1+u));k=(1+u/p)/(1+u)
    S=(w*b*y*y+w*z*(y-k)**2+b*z*k*k)/(w+b+z)
    V=(1-x*h*h/(a*a))/(1-x);j=I((V-1)/(V+1))
    return x*S-j*atanh_ratio(j,terms=64)

def tail(p,w):
    return log_pos(I(1+w))/2-(2*w+3*w*w+2*w**3/p)/(4*(1+w)**2)

def main():
    t0=perf_counter()
    # Upper rational endpoints for the unique boundary equation on the outer branch.
    upper={4:F('1.57'),6:F('5.738796'),8:F('10.860398'),10:F('16.6658')}
    maxcap={5:F('.74'),7:F('1.001'),9:F('1.24'),11:F('1.45')}
    rows=[]
    for p in range(4,12):
        if p in upper:
            w=upper[p]; assert tail(p,w).hi<0 and tail(p,F(p-3)).lo>0
            n=4 if p==4 else 8
            tasks=[('all',F(0),F(p-3),n),('max',F(0),F(p-3),n),('outer',F(p-3),w,n)]
        else:
            assert (maxcap[p]+1)**2>1+F(p-1,2)
            tasks=[('all',F(0),F('.5'),4),('max',F(0),maxcap[p],4)]
        for kind,L,R,n in tasks:
            for sign in ((1,-1) if p%2 else (1,)):
                t=perf_counter()
                cells=cover(numerator(kind,L,R,n,p,sign))
                for a,b,c,d,top in cells:
                    rows.append((p,kind,sign,L,R,n,a,b,c,d,top))
                print(p,kind,sign,L,R,len(cells),f'{perf_counter()-t:.3f}s',flush=True)
    assert len(set((r[0],r[1],r[2]) for r in rows))==28
    target=Path(__file__).with_name('finite-ranges.csv')
    with target.open('w') as handle:
        wr=csv.writer(handle)
        wr.writerow(('p','branch','sign','parameter_lo','parameter_hi','atanh_terms','x_lo','x_hi','parameter_fraction_lo','parameter_fraction_hi','Bernstein_upper'))
        wr.writerows(rows)
    try: cover(numerator('outer',F(1),F(2),4,4))
    except Failed: pass
    else: raise AssertionError
    z=outer_point(4,F(2),F('0.999'))
    assert z.lo>I('.004').hi
    print("Actual excess for changed p4 outer interval at u=2,q=.999",float(F(z.lo,UNIT)))
    print("Finite parameter checks",len(rows),"accepted rectangles; elapsed",perf_counter()-t0)
if __name__=='__main__':
    assert __debug__
    main()
