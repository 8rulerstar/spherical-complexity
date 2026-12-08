"""Standalone Arb integration on sheared half-line coordinates; no project imports."""
from functools import lru_cache
from math import comb,factorial
from flint import arb as A,ctx
ctx.prec=155
b,e=A('.001'),A('.75')
c,H=b+A('2.3'),A('1.82')
L=A(10); R=A(1)


def psi(x):
    return ((x-c)**2-H)**2


@lru_cache(None)
def nodes(n,parts):
    roots=[A.legendre_p_root(n,i,weight=True) for i in range(n)]
    span=L/parts
    return tuple((span*(j+(s+1)/2),span*w/2) for j in range(parts) for s,w in roots)


def gaussian_constant(n,parts):
    return ((L/(parts*R))**(2*n))/((2*n+1)*comb(2*n,n)**2)


def site(l):
    g,k=A('-.3549'),A('.025')
    n,parts=16,18
    vals=[A(0) for t in range(5)]
    for z,w in nodes(n,parts):
        x=z+b
        val=w*(-(x-e)**2/2+l*x+g*x*x-k*psi(x)).exp()/(2*A.pi()).sqrt()
        for j in range(5):
            vals[j]+=val
            val*=x
    # Moving a single real coordinate into its complex unit disk.
    cont=(-l*l/(4*g)+(-g+A('.5'))*R**2+4*k*R**2*(H+2*R**2)).exp()
    quad=L*gaussian_constant(n,parts)*cont*(L+b+R)**4
    a=L+b
    q=l*a+g*a*a-k*psi(a)
    slope=l+2*g*a-4*k*(a-c)*((a-c)**2-H)
    assert slope < -1 and (a-c)**2>H
    tail=q.exp()*sum(comb(4,j)*factorial(j)*a**(4-j) for j in range(5))
    return [x+A(0,(quad+tail).upper()) for x in vals]


def target():
    g,k=A('-.3549'),A('.025')
    left,right=A('1.73167660579'),A('1.73167660584')
    xl,xr=site(left),site(right)
    assert xl[1]/xl[0]<2*e<xr[1]/xr[0]
    for _ in range(12):
        mid=(left+right)/2
        a=site(mid)
        if a[1]/a[0]<2*e: left=mid
        elif a[1]/a[0]>2*e: right=mid
        else: break
    l=left.union(right); vals=site(l); mom=[x/vals[0] for x in vals]
    M=mom[2];v=M-4*e*e
    Y=mom[4]-4*c*mom[3]+(6*c*c-2*H)*M+(4*c*H-4*c**3)*2*e+(c*c-H)**2
    J=(A(2)).log()-e*e/2+vals[0].log()-2*e*l-g*M+k*Y
    return l,g,k,M,v,Y,J


def pair(r,z,l,g,k):
    # s=min(X,Y)-b and t=|X-Y|, density twice that on Y>=X.
    n,parts=14,20
    det=1-r*r
    norm=1/(A.pi()*det.sqrt())
    coord=nodes(n,parts)
    mass=mom=A(0)
    for s,ws in coord:
        x=b+s
        fx=l*x+g*x*x-k*psi(x)
        lin=2*x-2*z
        for t,wt in coord:
            y=x+t
            val=ws*wt*(-(lin+t)**2/(4*(1+r))-t*t/(4*(1-r))+fx+l*y+g*y*y-k*psi(y)).exp()
            mass+=val
            mom+=val*(x+t/2)
    # Bivariate tensor bound, one integration coordinate complex at a time.
    M=(-l*l/(2*g)-2*g*R**2+8*k*R**2*(H+2*R**2)+R**2/(1-abs(r))).exp()
    quad=2*L**2*gaussian_constant(n,parts)*M*(2*L+b+R)
    # Outside the sheared square Y>=10, with X<=Y. Ignore the Gaussian exponent.
    a=L
    q=l*a+g*a*a-k*psi(a)
    slope=l+2*g*a-4*k*(a-c)*((a-c)**2-H)
    assert slope< -1 and (a-c)**2>H
    tail=(q-l*l/(4*g)).exp()*(L**2+2*L+2)
    err=A(0,(quad+tail).upper())
    mass=norm*(mass+err);mom=norm*(mom+err)
    assert mass>0
    return -z*z/2+(1+r)/2*mass.log()+(mom/mass-2*z)**2/2


def score(q,zp,zm,l,g,k,target):
    _,_,_,M,v,Y,J=target
    w=(1+q)/2
    assert 2*g+4*k*H<0
    return (A(2).log()-w*w.log()-(1-w)*(1-w).log()-4*l*e-2*g*M+2*k*Y-2*J+
            pair(q,zp,l,g,k)+pair(-q,zm,l,g,k))


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    T=target();l,g,k,M,v,Y,J=T
    curv=v*(4*e*e-(2-v)**2)/(2-v)
    print('one-site linear tilt',l,'v',v,'quartic moment',Y,'J',J,'central curvature',curv,flush=True)
    assert J>A('.01029223657') and J<A('.01029223659') and curv<A('-.00396')
    q=A('.015');s=e*v/(2-v)
    cen=score(q,e+s*q,e-s*q,l,g,k,T)
    print('central trial .015',cen,flush=True)
    assert cen<0
    q=A('.821');zp,zm,l,g,k=map(A,['.7908808427482604','.3341116500302662','1.3585081361995661','-.2984841110877916','.041176984'])
    usual=score(q,zp,zm,l,g,k,T)
    moved=score(q,zp,zm+A('.15'),l,g,k,T)
    print('q=.821 ordinary',usual,'shifted',moved,flush=True)
    assert usual<A('-.0003145') and usual>A('-.0003146') and moved>A('.0048')
    print('unchanged checker with moved disagreement shift rejects the negative upper',flush=True)
