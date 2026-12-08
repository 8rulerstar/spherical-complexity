"""Four-derivative small-overlap coverage for the two-gate sextic law."""
import sys
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from curvature import gate,quadratic,minus_squares,R,Series,root,v,m,r,a,tau
import rows as row
from flint import ctx
ctx.prec=118
def rational(q):return R(q.numerator)/q.denominator
def box(t):return rational(t[0]).union(rational(t[1]))
qcap=F(1,100);ucap=F(2,25)
mean=R('1.5156').union(m) if '--translated' in sys.argv else (m.union(R('1.5161')) if '--up' in sys.argv else m)
def split(t):
    idx=max(range(len(t)),key=lambda k:t[k][1]-t[k][0])
    lo,hi=t[idx];mid=(lo+hi)/2
    assert hi-lo>F(1,10**10)
    return [t[:idx]+(pair,)+t[idx+1:] for pair in ((lo,mid),(mid,hi))]
def central(c):
    result=Counter();amount=0;worst=-1
    base=quadratic(m=mean)
    for face,sign in [(1,1),(2,1),(2,-1),(3,1),(3,-1)]:
        domain=[(F(0),ucap),(F(0),F(1)),(F(-1),F(1)),(F(-1),F(1))]
        domain[face]=(F(sign),F(sign));todo=[tuple(domain)]
        while todo:
            t=todo.pop();amount+=1
            h,z,x,y=map(box,t)
            if h*z>rational(qcap):
                result['outside']+=1;continue
            s=h**2;zz=z**2;Q=1-s*zz
            T=-v*zz+mean*r*z*x+v*z*y
            row_remainder=z**4/(6*Q)+T*zz/Q+v*x**2*zz*(3-s*zz)/(2*Q**2)
            width=h.upper()
            radial=Series([(-width).union(width),R(1)],prec=5)
            gate_four=gate(radial*z,radial*x,radial*y,m=mean)[4]
            angular=row.canonical_local_error(c,h,z,x,y)
            upper=minus_squares(z,x,y,base)+s*(row_remainder+2*gate_four+angular)
            if upper<R('-.00001'):
                worst=max(worst,float(upper.upper()));result['accept']+=1;continue
            todo.extend(split(t))
    assert amount==2*sum(result.values())-5 and result['accept']>0
    print('homogeneous',amount,dict(result),'upper',worst,flush=True)
    return amount,result
def outer(c):
    @lru_cache(10000)
    def pressure(i,j):
        return row.pressure(c,R(i)/1000,R(j)/1000,32)
    parts=[(F(-1),-ucap),(-ucap,ucap),(ucap,F(1))]
    todo=[((F(0),qcap),u,w) for i,u in enumerate(parts) for j,w in enumerate(parts) if (i,j)!=(1,1)]
    visited=0;result=Counter();worst=-1
    penalty=tau-1-tau.log()
    while todo:
        bounds=todo.pop();visited+=1
        q,x,y=map(box,bounds);Q=1-q**2
        K=x**2/Q;B=y+q*K
        if K>1 or abs(B)>1-K:
            result['outside']+=1;continue
        S=(1-K)**2+B**2;md=mean*K+2*r*x*(B-q)/Q
        offset=a*a/2+penalty
        if S>0:offset-=(md-a)**2/(2*S)
        upper=q**4/(6*Q)+(-v*q*q+mean*r*q*x+v*q*y)/Q+v*(1+q**2)*x**2/(2*Q**2)+offset
        if upper-x**2<0 or upper-y**2/(2*(1+(24*c[4][0]).sqrt()))<0:
            result['entropy']+=1;continue
        i=max(-260,min(260,round(float(x.mid())*1000)))
        j=max(-210,min(210,round(float(y.mid())*1000)))
        lp,lm=pressure(i,j)
        val=upper-2*R(i)/1000*x-R(j)/1000*y+(lp+lm+q*(lp-lm))/2
        if val<0:
            result['plane']+=1;worst=max(worst,float(val.upper()));continue
        todo.extend(split(bounds))
    assert visited==2*sum(result.values())-8
    print('outer',visited,dict(result),'largest accepted entropy plane',worst,flush=True)
    return visited,result
if __name__=='__main__':
    c=row.coeffs(row.moments(32),32)
    on,oc=outer(c);cn,ic=central(c)
    counts=(on,oc['outside'],oc['entropy'],oc['plane'],cn,ic['outside'],ic['accept'])
    expected=(380,2,117,75,831,122,296) if '--translated' in sys.argv else (380,2,117,75,639,84,238)
    if '--up' in sys.argv:expected=(380,2,117,75,681,92,251)
    assert counts==expected
    print('mean enclosure',mean,'central coefficient',quadratic(m=mean)[-1],flush=True)
    altered=quadratic(m=mean,tau=R('1.015'))
    assert altered[-1]>0
    print('shift norm to 1.015: exact saddle violates the central comparison',altered[-1],flush=True)
