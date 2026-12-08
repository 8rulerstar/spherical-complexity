"""Calibrate and check a compact one-site polynomial density with Arb."""
from flint import arb as A,acb as Z,ctx
from math import comb
from pathlib import Path
import json
from functools import lru_cache
ctx.prec=142
P=Path(__file__).parent
cfg=json.loads((P/'law.json').read_text())
e,b,L,a=map(A,[cfg['e'],cfg['b'],cfg['L'],cfg['a']]);m=2*e;sc=A('.7');coeffs=list(map(A,cfg['coeffs']));DM=int(cfg['moments'])
def power(x,l):
    t=(x-m)/sc
    s=0
    for c in reversed([l]+coeffs):s=(s+c)*t
    return -(x-e)**2/2+s
@lru_cache(None)
def quad(n):return [A.legendre_p_root(n,i,weight=True) for i in range(n)]
def moments(l,n,j):
    w=(L-b)/j;R=w
    out=[A(0) for i in range(DM+1)]
    for k in range(j):
        mid=b+(k+A('.5'))*w;z=Z(mid+A(0,(w/2+R).upper()),A(0,R.upper()))
        sup=power(z,l).real.exp().upper()*(1+abs((z-m)/sc).upper())**DM
        err=w*sup*(w/R)**(2*n)/((2*n+1)*comb(2*n,n)**2)
        for f in range(DM+1):out[f]+=A(0,err.upper())
        for pt,wt in quad(n):
            x=mid+pt*w/2;t=(x-m)/sc;y=power(x,l).exp()*wt*w/2
            for i in range(DM+1):
                out[i]+=y;y*=t
    return out
@lru_cache(None)
def checked(n=25,j=43):
    c=A(cfg['lcenter']);lo=c-A('1e-12');hi=c+A('1e-12')
    assert moments(lo,n,j)[1]<0<moments(hi,n,j)[1]
    l=lo.union(hi);z=moments(l,n,j);T=[u/z[0] for u in z];v=sc**2*T[2]
    J=A(2).log()-e**2/2+(z[0]/(2*A.pi()).sqrt()).log()-sum(c*T[i+2] for i,c in enumerate(coeffs))-a*a/4
    P0=1-v/2-a*m+a*a;h=(1-a*a)/2;det=P0*h-a*a*v
    cv=v*(v-(2-m)*(1-a))*((2+m)*(1+a)-v)/(8*det)
    assert J>A(cfg['Jlo']) and cv<A(cfg['curvhi']) and det>0
    return l,T,z[0],v,J,cv
if __name__=='__main__':
    for n,j in [(25,43),(22,56)]:
        l,T,z,v,J,cv=checked(n,j);print(n,j,'v',v,'J',J,'curv',cv,'F4',T[4]/T[2]**2)
