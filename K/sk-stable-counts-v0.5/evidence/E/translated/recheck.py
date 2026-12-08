"""Alternate CDF, Gaussian shift and precision parameterization for all endpoint boxes."""
from pathlib import Path
from fractions import Fraction as F
from bisect import bisect_left
import math, csv, gzip, importlib.util,sys
here=Path(__file__).absolute().parent
s=importlib.util.spec_from_file_location('corr_integral',here.parent/'map/center/recheck.py')
cc=importlib.util.module_from_spec(s);s.loader.exec_module(cc)
A,S,rat=cc.A,cc.S,cc.rat
def one(e,b,v):
    # Parametrize by the untruncated mean instead of beta.
    def gap(t):
        s=cc.density(t)/cc.C(t);beta=(t+s)/(2*e-b)
        return 1-s*(t+s)-beta*beta*v
    lo,hi=F('.5'),F('2.8')
    for j in range(73):
        m=(lo+hi)/2;g=gap(rat(m))
        if g>0:lo=m
        elif g<0:hi=m
        else:raise ValueError('unseparated bracket')
    assert gap(rat(lo))>0>gap(rat(hi))
    t=rat(lo).union(rat(hi));s=cc.density(t)/cc.C(t);beta=(t+s)/(2*e-b);k=(1-beta**2)/2
    l=beta*t+b*beta**2-e
    # Separate the canonical tilt and undo both linear and quadratic potentials.
    z=-beta.log()+cc.C(t).log()-e**2/2+(b*beta+t)**2/2
    J=A(2).log()-e**2/2+z-2*e*l-(4*e**2+v)*k
    return l,k,J
def score(e,b,v,prm,q0,trial,order):
    l,g,J=prm;q=S([q0,1],prec=order)
    if trial:zp,zm,l,g=trial
    else:
        a=e*v/(2-v);zp,zm=e+a*q,e-a*q
    ans=A(2).log()-4*e*l-2*(4*e**2+v)*g-2*J
    for r,z in ((q,zp),(-q,zm)):
        u=1+r;den=(1-2*g*u)*(1-2*g*(1-r));scale=1-2*g*(1-r*r)
        sig=(scale/den).sqrt();m=(z+u*l)/(1-2*g*u)
        prob,der=cc.orth((m-b)/sig,r/scale)
        logp=(2*g*z*z+2*z*l+u*l*l)/(1-2*g*u)-den.log()/2+prob.log()
        grad=m-2*z+u/(1-2*g*u)*der/(2*sig*prob)
        ans+=-u/2*(u/2).log()-z*z/2+u*logp/2+grad*grad/2
    return ans
def main():
    rows=list(csv.DictReader((here/'trials.csv').open()))
    boxes=list(csv.DictReader(gzip.open(here/'endpoint-boxes.csv.gz','rt')))
    summary=list(csv.DictReader((here/'certified-segments.csv').open()));assert len(summary)==12
    for row in summary:
        same=lambda x:(x['family'],x['side'])==(row['family'],row['side'])
        p=[x for x in rows if same(x)];Q=[F(x['q']) for x in p]
        vals=[tuple(A(x[k]) for k in ('plus','minus','lam','gam')) for x in p]
        e,b,v=[A(row[k]) for k in ('e','b','v')];prm=one(e,b,v)
        assert A(row['J_lo'])<prm[-1]<A(row['J_hi'])
        def check(lo,hi,trial,central,depth=0):
            low,high=rat(lo),rat(hi);c=(2*low+3*high)/5;cell=low.union(high)
            z=2*score(e,b,v,prm,cell,None,3)[2] if central else score(e,b,v,prm,c,trial,1)[0]+score(e,b,v,prm,cell,trial,2)[1]*(cell-c)
            if z.is_finite() and z<0:return 1
            assert depth<12
            m=(lo+hi)/2;return check(lo,m,trial,central,depth+1)+check(m,hi,trial,central,depth+1)
        total=0
        for x in filter(same,boxes):
            lo,hi=F(x['q_lo']),F(x['q_hi']);q=(lo+hi)/2;i=bisect_left(Q,q)
            w=rat((q-Q[i-1])/(Q[i]-Q[i-1]))
            trial=tuple(a+w*(b-a) for a,b in zip(vals[i-1],vals[i]))
            total+=check(lo,hi,trial,x['quantity']=='curvature')
        tail=rat('.0003');assert -tail*tail.log()-(1-tail)*(1-tail).log()<prm[-1]
        assert total>=int(row['leaves']);print(row['family'],row['side'],prm[-1],total,flush=True)
if __name__=='__main__':main()
