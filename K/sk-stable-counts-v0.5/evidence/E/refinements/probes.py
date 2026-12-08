"""[수치만] Site moments of the optimized two-moment pair saddle."""
from pathlib import Path
import sys
import numpy as np
from math import exp,pi,sqrt
from scipy.special import ndtr
from scipy.integrate import quad_vec
D=Path(__file__).parent.absolute();sys.path.insert(0,str(D.parent/'pair'))
from pair import one,solve,evaluate
def density(x,a,r,l,g):
    up=1+r;un=1-r;vp=up/(1-2*g*up);vm=un/(1-2*g*un)
    sig=sqrt((vp+vm)/2);rr=(vp-vm)/(vp+vm)
    mu=(a/up+l)*vp
    return exp(-.5*((x-mu)/sig)**2)*ndtr((mu+rr*(x-mu))/(sig*sqrt(1-rr*rr)))/(sig*sqrt(2*pi))
def row_moments(a,r,l,g):
    m,_=quad_vec(lambda x:density(x,a,r,l,g)*np.array([1,x,x*x,x**3,x**4]),0,np.inf)
    return m/m[0]
def get(e,q):
    l,g,s,A,t,M=one(e)
    sol=solve(q,e,M,[e,e,l,g]);w=(1+q)/2
    base=row_moments(e,0,l,g); current=sum(z*row_moments(a,r,*sol[-2:]) for z,a,r in zip((w,1-w),sol[:2],(q,-q)))
    return base,current,evaluate(sol,q,e,M)[2]-2*s
if __name__=='__main__':
    for e in (.72,.74,.74565,.746,.747,.748,.749,.75):
        q=.748 if e<.748 else .8
        base,cur,gap=get(e,q)
        print(e,q,gap,base[3:],cur[3:]-base[3:])
