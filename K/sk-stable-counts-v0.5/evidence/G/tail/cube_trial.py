"""Directed finite-temperature upper bound on all configurations at e=.763."""
from math import ceil
from flint import arb as A, fmpz_poly, ctx

ctx.prec=128
S=10**30
beta=A(14)
density0=(2*A.pi()).rsqrt()
def exp_ceil(x):
    return int((S*x).upper().ceil().unique_fmpz())
def phi(x):
    return density0*(-x*x/2).exp()
def tail(x):
    return (x/A(2).sqrt()).erfc()/2
def integrate(nodes,h,length,mass):
    sd=length.sqrt()
    k=ceil(float(((9*sd+mass*length)/h).upper()))+1
    w=[0]*(2*k+1)
    for j in range(k):
        l=A(j)*h/sd
        u=A(j+1)*h/sd
        p=tail(l)-tail(u)
        first=sd*(phi(l)-phi(u))/h-j*p
        assert p>first>0
        for sign in (-1,1):
            w[k+sign*j]+=exp_ceil(p-first)
            w[k+sign*(j+1)]+=exp_ceil(first)
    n=len(nodes)-1
    vals=[exp_ceil((mass*g).exp()) for g in nodes]
    vals+= [exp_ceil((mass*(nodes[n]+j*h)).exp()) for j in range(1,k+1)]
    assert k<len(vals)
    conv=fmpz_poly(vals[k:0:-1]+vals)*fmpz_poly(w)
    rem=2*(mass*mass*length/2).exp()*tail((k*h-mass*length)/sd)
    return [((A(conv[2*k+j])/S**2+A(vals[j])*rem/S).log()/mass).upper() for j in range(n+1)]

def run(den):
    h=A(1)/den;grid=[i*h for i in range(4*den+1)]
    edges=list(map(A,('0','.227','.419','.577','.705','.805','.881','.935','.970','.992','1')))
    g=list(map(A,('.15','.42','.65','.89','1.17','1.50','2.05','2.94','4.6','14')))
    assert len(g)+1==len(edges) and all(a<b for a,b in zip(g,g[1:])) and g[-1]==beta
    intervals=list(zip(edges,edges[1:],g))
    delta=1-edges[-2]
    nodes=[beta*delta/2+x+((-2*beta*x).exp()).log1p()/beta for x in grid]
    for a,b,t in reversed(intervals[:-1]):
        nodes=integrate(nodes,h,b-a,t)
    correction=sum(t*(b*b-a*a)/4 for a,b,t in intervals)
    upper=beta*(nodes[0]-correction-A('.763'))
    print('denominator',den,'calculated upper',upper.str(19))
    return upper
if __name__=='__main__':
    coarse,fine=run(220),run(440)
    assert coarse<A('.004089726') and fine<A('.003767907')
    for estimator in (coarse,fine):
        assert estimator<A('.006')
        # Repeat the identical comparison using a smaller claimed cap.
        assert not estimator<A('.003')
    print('both computed caps pass .006 and fail .003')
