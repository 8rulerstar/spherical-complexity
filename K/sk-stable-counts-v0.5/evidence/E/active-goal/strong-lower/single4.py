"""Univariate Arb integration and increasing mean equation for the positive quartic target."""
from flint import arb as A,ctx
import math
from functools import lru_cache
ctx.prec=148
b,e,g,k=map(A,['.001','.75','-.3549','.025'])
d,h=map(A,['2.3','1.82'])
@lru_cache(None)
def nodes(N,j):
    pairs=[A.legendre_p_root(N,i,weight=True) for i in range(N)]
    L=A(12);span=(L-b)/j
    return [(b+(t+(z+1)/2)*span,w*span/2) for t in range(j) for z,w in pairs]
def moments(l,N,j):
    L=A(12);R=A(2);w=(L-b)/j
    C=((1-2*g)*R**2/2+l*l/(-4*g)+4*k*R*R*(h+2*R*R)).exp()*(L+R)**4/(2*A.pi()).sqrt()
    err=(L-b)*C*(w/R)**(2*N)/((2*N+1)*math.comb(2*N,N)**2)
    y=L-b-d;p=-(L-e)**2/2+l*L+g*L*L-k*(y*y-h)**2
    assert -(L-e)+l+2*g*L-4*k*y*(y*y-h)<-1 and y*y>h
    err+=p.exp()*sum(math.comb(4,i)*math.factorial(i)*12**(4-i) for i in range(5))
    a=[A(0) for i in range(5)]
    for x,wt in nodes(N,j):
        psi=((x-b-d)**2-h)**2;w0=wt/(2*A.pi()).sqrt()*(-(x-e)**2/2+l*x+g*x*x-k*psi).exp()
        for i in range(5):a[i]+=w0;w0=w0*x
    return [x+A(0,err.upper()) for x in a]
def params(ind=False,center='1.73167660581226'):
    n,j=(20,9) if ind else (24,7)
    l=A(center);eps=A('3e-13')
    L,R=l-eps,l+eps
    s=moments(L,n,j);t=moments(R,n,j)
    assert s[1]/s[0]<2*e<t[1]/t[0]
    l=L.union(R);z=moments(l,n,j);mom=[a/z[0] for a in z]
    M=mom[2];v=M-(2*e)**2;c=b+d
    Y=mom[4]-4*c*mom[3]+(6*c*c-2*h)*M+(4*c*h-4*c**3)*2*e+(c*c-h)**2
    # Use the exact mean 2e in the linear terms.
    J=A(2).log()-e*e/2+z[0].log()-2*l*e-g*M+k*Y
    assert J>0 and v>0
    if center=='1.73167660581226':assert A('.0102922')<J<A('.0102923') and A('.4959')<v<A('.4961')
    return l,g,k,M,v,Y,J
