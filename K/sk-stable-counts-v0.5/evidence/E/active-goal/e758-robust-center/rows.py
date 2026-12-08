"""Arb moment and two-copy pressure upper bounds for the .758 robust trial."""
from pathlib import Path
from math import factorial,comb
from flint import arb as R, acb as Z,ctx
import sys
ctx.prec=118
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'e758-frame'/'shape-proof'))
import single
ctx.prec=118
v=R(single.cfg['vlo']).union(R(single.cfg['vhi'])); r=v.sqrt()
m=single.m; a=single.a
def moments(deg,n=25,cells=72):
    rule=[R.legendre_p_root(n,i,weight=True) for i in range(n)]
    w=(single.L-single.b)/cells; radius=w
    l=single.checked()[0]
    out=[R(0) for _ in range(deg+1)]
    error=[R(0) for _ in out]
    for j in range(cells):
        mid=single.b+(j+R('.5'))*w
        disk=Z(mid+R(0,(w/2+radius).upper()),R(0,radius.upper()))
        bound=single.power(disk,l).real.exp().upper()
        rr=abs((disk-m)/r).upper()
        c=w*(w/radius)**(2*n)/((2*n+1)*comb(2*n,n)**2)
        for k in range(deg+1):
            error[k]+=c*bound
            bound*=rr
        for node,wt in rule:
            h=mid+w*node/2
            val=w*wt*single.power(h,l).exp()/2
            u=(h-m)/r
            for k in range(deg+1):
                out[k]+=val;val*=u
    out=[z+R(0,err.upper()) for z,err in zip(out,error)]
    out=[x/out[0] for x in out];out[0]=R(1);out[1]=R(0);out[2]=R(1)
    return out

# E[(x(U+V)+yUV)^k], polynomial coefficients for every x^i y^(k-i).
def coeffs(mu,limit):
    return [[comb(k,i)*sum(comb(i,j)*mu[k-i+j]*mu[k-j] for j in range(i+1))/factorial(k)
            for i in range(k+1)] for k in range(limit+1)]

def pressure(c,u,w,degree=24):
    """Two outward cumulant upper bounds at fixed (u,w)."""
    uk=[R(1)];wk=[R(1)]
    for _ in range(degree):uk.append(uk[-1]*u);wk.append(wk[-1]*w)
    plus,minus=R(1),R(1)
    for k in range(2,degree):
        term=sum(co*uk[i]*wk[k-i] for i,co in enumerate(c[k]))
        plus+=term;minus+=(-1)**k*term
    k=degree
    moment=sum(co*uk[i]*wk[k-i] for i,co in enumerate(c[k]))
    xmax=((single.L-m)/r).upper()
    tail=(2*xmax*abs(u)+xmax*xmax*abs(w)).exp()*moment.upper()
    return (plus+tail).log().upper(),(minus+tail).log().upper()

def canonical_local_error(c,s,z,x,y):
    # Bound each monomial at this cell; signs of the low moments are retained
    # where doing so decreases the upper bound. All divisors already included.
    kmax=12;sm=s.upper()
    xm=abs(x).upper(); ym=abs(y).upper()
    xx=[R(1)]; yy=[R(1)]
    for k in range(kmax):xx.append(xx[-1]*xm);yy.append(yy[-1]*ym)
    zz=z.upper();maxU=((single.L-m)/r).upper()
    total=R(0)
    for k in range(3,kmax+1):
        mag=sum(abs(co)*xx[i]*yy[k-i] for i,co in enumerate(c[k]))
        if k==kmax:mult=(sm*(2*xm*maxU+ym*maxU**2)).exp()
        elif k%2:mult=zz
        else:mult=R(1)
        total+=mag*mult*sm**(k-4+(k%2))
    return total.upper()
