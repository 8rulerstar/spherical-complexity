"""Ball bounds for the profiled quartic at contact using the normalized Stiefel entropy."""
from flint import arb as A,ctx
from math import comb
ctx.prec=180
one=A(1)
def moments(t):
    h=(-t*t/2).exp()/((2*A.pi()).sqrt()*(-t/ A(2).sqrt()).erfc()/2)
    m=t+h
    raw=[one,m]
    for j in range(2,5):raw.append(t*raw[-1]+(j-1)*raw[-2])
    return m,[sum(comb(j,k)*(-m)**(j-k)*raw[k] for k in range(j+1)) for j in range(5)]
def is4(m,r):
    # General polynomial expectations in two independent centered fields.
    v=r[2];d=2-m
    def es(items):
        return sum(c*r[i]*r[j] for (i,j),c in items.items())
    def mult(x,y):
        h={}
        for (i,j),a in x.items():
            for (k,l),b in y.items():h[i+k,j+l]=h.get((i+k,j+l),0)+a*b
        return h
    X=({(0,1):1,(1,0):1},{(0,2):1,(2,0):1,(0,0):-2*v})
    U={(0,1):d/v,(1,0):d/v,(1,1):d*d/(v*v)};T=mult(U,U)
    x,y=X
    a,b,c=es(mult(x,x)),es(mult(x,y)),es(mult(y,y))
    p,r2=(es(mult(w,U))+es(mult(w,T))/2 for w in X)
    assert a*c-b*b>0
    return ((c*p*p-2*b*p*r2+a*r2*r2)/(2*(a*c-b*b))
            -es(mult(U,T))/6-(es(mult(T,T))-3*es(T)**2)/24)
def bracket(target):
    l,r=A('1.08'),A('2')
    def res(t):
        m,r=moments(t)
        return m+r[2]-2 if target is None else m-2*target
    assert res(l)<0<res(r)
    for i in range(115):
        mid=(l+r)/2
        if res(mid)>0:r=mid
        else:
            assert res(mid)<0
            l=mid
    return l.union(r)
def curve(target,L):
    t=bracket(target);m,r=moments(t);v=r[2];d=2-m;s=v/d-1
    rg=[one,A(0),v,A(0),3*v*v]
    inf=one/6+is4(m,rg)-is4(m,r)
    k=1+d*L/(1+L*s);ell=d/((1+(L-1)*s)*(1+L*s))
    return inf,inf-k*ell**3-ell**4/4
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    for e,L,lo,up in [(None,1,-.484,-.483),('0.68',128,.03847,.03849),('0.674',512,.03074,.03076),('0.673',512,-.01637,-.01634),('0.673',1024,.02780,.02782)]:
        inf,fin=curve(A(e) if e else None,L)
        if e is None:
            assert A('.02946')<inf<A('.02948') and not inf<A('.02946')
        print(e,L,'infinite-path limit',inf,'finite-history coefficient',fin,flush=True)
        assert A(str(lo))<fin<A(str(up)),(e,L,fin)
        assert not fin<A(str(lo)), 'shifted upper should fail'
