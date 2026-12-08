"""Check the edge update against rational, independently reconstructed Jacobi coefficients."""
from fractions import Fraction as F
from math import prod

def moments(a,b):
    v=[F(1)]+[F(0)]*len(a)
    values=[v[0]]
    for _ in range(2*len(a)):
        w=[F(0)]*len(v)
        for j,x in enumerate(v):
            if j<len(a):
                w[j+1]+=x
                w[j]+=a[j]*x
            if j:
                w[j-1]+=b[j-1]*x
        v=w
        values.append(v[0])
    return values

def reconstruct(m,n):
    def dot(x,y,offset=0):
        return sum(xi*yj*m[i+j+offset] for i,xi in enumerate(x) for j,yj in enumerate(y))
    a,b=[],[]
    prev=[]
    p=[F(1)]
    for _ in range(n):
        h=dot(p,p)
        diag=dot(p,p,1)/h
        nxt=[F(0)]+p
        for j,v in enumerate(p): nxt[j]-=diag*v
        for j,v in enumerate(prev): nxt[j]-=b[-1]*v
        a.append(diag)
        b.append(dot(nxt,nxt)/h)
        prev,p=p,nxt
    return a,b

def verify(a,b,ell):
    n=len(a)
    h=[F(1)]
    p=[F(1),2-a[0]]
    for j in range(n):
        h.append(h[-1]*b[j])
        if j: p.append((2-a[j])*p[-1]-b[j-1]*p[-2])
    A=1+ell*sum(x*x/y for x,y in zip(p[:-1],h[:-1]))
    u=ell*p[-2]**2/(h[-2]*A)
    z=ell*p[-1]**2/(h[-1]*A)
    t=ell*p[-2]*p[-1]/(h[-2]*A)
    mu=moments(a,b)
    ap,bp=reconstruct([(x+ell*2**j)/(1+ell) for j,x in enumerate(mu)],n)
    assert reconstruct(mu,n)==(a,b)
    assert A>0 and 1+z>0 and all(x>0 for x in bp)
    assert prod(bp)/prod(b)==(1+z)/(1+ell)
    rational_change=(sum(x*x for x in ap)-sum(x*x for x in a))/4+(sum(bp)-sum(b))/2
    expected=t-b[-1]*u/2-t*t/4
    assert rational_change==expected
    assert rational_change!=t-b[-1]*u/2+t*t/4
    return p[-1]==b[-1]*p[-2],t,u,z

for n in range(2,10):
    for contact in (False,True):
        a=[F(2,3)]+[F(-(j%3),13) for j in range(1,n)]
        b=[F(7,9)]+[F(17+(j%2),19) for j in range(1,n)]
        if contact:
            pp,p=F(1),2-a[0]
            for j in range(1,n-1):
                pp,p=p,(2-a[j])*p-b[j-1]*pp
            a[-1]=2-b[-1]-b[-2]*pp/p
        for ell in (F(1,17),-F(1,10**7)):
            hit,t,u,z=verify(a,b,ell)
            assert hit==contact
            if contact: assert t==z==b[-1]*u
print('32 exact rational comparisons on and off contact; reversing the t² sign fails in every case')
