"""Outward tests at overlap 0 through .04, including all signed row macrostates."""
from central import *
from stable_quadratic import centered
from functools import lru_cache
from fractions import Fraction as F
from collections import Counter
import argparse
u_cap=F(2,25);q_cap=F(1,100) if "onepercent" in sys.argv else F(1,200)
mean=m if "translated" not in sys.argv else R("1.514").union(m)
def pt(x):return R(x.numerator)/x.denominator
def box(interval):return pt(interval[0]).union(pt(interval[1]))
def sq(x):return x**2
def ent0(q):return q**4/(6*(1-q**2))
def gate_full(q,x,y,gate=a):
    Q=1-q**2;k=x**2/Q;bw=y+q*k;S=(1-k)**2+bw**2
    mg=mean*k+2*r*x*(bw-q)/Q
    G=gate**2/2
    if S>0:G-=sq(mg-gate)/(2*S)
    return (ent0(q)+(-v*q*q+mean*r*q*x+v*q*y)/Q+
            v*(1+q**2)*x**2/(2*Q**2)+G)

def split(z):
    j=max(range(len(z)),key=lambda j:z[j][1]-z[j][0])
    lo,hi=z[j];mid=(lo+hi)/2
    assert hi-lo>F(1,10**9),z
    return [z[:j]+((lo,mid),)+z[j+1:],z[:j]+((mid,hi),)+z[j+1:]]

def inner(c,gate=a,check_only=False):
    n=0;leaves=Counter(); worst=-1e10
    G=[(F(0),u_cap),(F(0),F(1)),(F(-1),F(1)),(F(-1),F(1))]
    for idx,sgn in [(1,1),(2,1),(2,-1),(3,1),(3,-1)]:
        init=list(G);init[idx]=(F(sgn),F(sgn));todo=[tuple(init)]
        while todo:
            params=todo.pop();n+=1
            s,z,x,y=map(box,params)
            if s*z>pt(q_cap):leaves['outside']+=1;continue
            # Positive remainder per homogeneous squared radius. The rational bound
            # for even monomials can be expensive; start with a cached coarse one.
            e1=make_error_cached(float(s.upper()))
            val=centered(s,z,x,y,e1,gate,mean)
            if not val<R('-.00001'):
                rem=canonical_local_error(c,s,z,x,y)
                val=centered(s,z,x,y,(rem,R(0)),gate,mean)
            if val<R('-.00001'):
                worst=max(worst,float(val.upper()));leaves['accepted']+=1;continue
            if check_only and n>10000:return False
            todo.extend(split(params))
    assert n==2*sum(leaves.values())-5 and leaves['accepted']>0
    if {'translated','onepercent'} <= set(sys.argv): assert n==1173 and leaves['accepted']==386
    print('homogeneous center',n,dict(leaves),'worst upper',worst,flush=True)
    return True
@lru_cache(None)
def cached_error_bound(n):
    return make_error(C,R(n)/1000)
def make_error_cached(s):
    from math import ceil
    return cached_error_bound(ceil(s*1000)+1)
@lru_cache(10000)
def at(i,j):
    return pressure(C,R(i)/1000,R(j)/1000,32)
def outer():
    n=0;leaves=Counter();worst=-1e10
    # Disjoint except faces, covering the complement of the centered macro square.
    xs=[(F(-1),-u_cap),(-u_cap,u_cap),(u_cap,F(1))]
    todo=[((F(0),q_cap),u,w) for i,u in enumerate(xs) for j,w in enumerate(xs) if (i,j)!=(1,1)]
    while todo:
        params=todo.pop();n+=1
        q,x,y=map(box,params)
        Q=1-q**2;K=x**2/Q;B=y+q*K
        if K>1 or abs(B)>1-K:leaves['outside']+=1;continue
        base=gate_full(q,x,y)
        if base-x**2<0 or base-y**2/(2*(1+R('3.09781')))<0:
            leaves['entropy']+=1;continue
        # Fixed entropy plane, clamped where the high moment tail loses accuracy.
        xv=float(x.mid());yv=float(y.mid())
        i=max(-260,min(260,round(xv*1000)));j=max(-210,min(210,round(yv*1000)))
        lp,lm=at(i,j)
        val=base-2*R(i)/1000*x-R(j)/1000*y+(lp+lm+q*(lp-lm))/2
        if val<0:
            worst=max(worst,float(val.upper()));leaves['plane']+=1;continue
        todo.extend(split(params))
    assert n==2*sum(leaves.values())-8 and leaves['plane']>10
    if {'translated','onepercent'} <= set(sys.argv): assert n==352 and leaves['plane']==66
    print('outer macro square',n,dict(leaves),'worst strict plane',worst,flush=True)
if __name__=='__main__':
    if not {'inner','outer','control'}.intersection(sys.argv):
        raise SystemExit('Specify inner, outer or control.')
    C=coeffs(moments(32),32)
    from itertools import product
    from time import monotonic
    if 'outer' in sys.argv:outer()
    if 'inner' in sys.argv:assert inner(C)
    if 'control' in sys.argv:
        # Choose scaled macro direction maximizing the ungated quadratic at q=0+.
        witness=homogeneous(R(0),R(1),m*r/(2-v),v,(R(0),R(0)),R(0))
        assert witness>R('.01')
        print('no-Rayleigh curvature witness',witness,'negative comparison rejected')
