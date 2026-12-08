"""Full-c certificates for integer p. Python-flint directed real balls."""
from fractions import Fraction as Q
from pathlib import Path
from flint import arb as R,ctx
ctx.prec=145
ROOT=Path(__file__).parent
DEGREES=list(range(4,100))

def r(x):
    if isinstance(x,Q):return R(x.numerator)/x.denominator
    return R(x)
def T(p,u):
    return u.log1p()/2-(2*u+3*u**2+2*u**3/p)/(4*(1+u)**2)
def root(p):
    a=Q(p-3); b=Q(2*p)
    while T(p,r(b))>0:b*=2
    assert T(p,r(a))>0 and T(p,r(b))<0
    for _ in range(110):
        z=(a+b)/2
        y=T(p,r(z))
        if y>0:a=z
        else:
            assert y<0
            b=z
    return r(a).union(r(b)),b
def inside(p,u):
    return (2+u)*(1+(p+2)*u/2+2*(p-1)*u**2/p)/((1+u)*(2+p*u))
def outside(p,u):
    return (1+3*u/2+u**2/p)/(1+u)
def tan_div(p,U,W):
    # (tangent from W - outside onset)/(sqrt(W)-sqrt(U))
    return ((W.sqrt()+U.sqrt())*(1/r(p)+(p-2)/(2*p*(1+U)*(1+W)))
            -W.sqrt()*(1+W/p)/(1+W))

def lower_function(p,panels=40):
    a=[r(Q(j,panels)) for j in range(panels+1)]
    k=p-2
    ends=[t**k for t in a]
    cells=[]
    for i in range(panels):
        avg=(a[i+1]**(k+1)-a[i]**(k+1))*panels/(k+1)
        w=(avg-ends[i])/(ends[i+1]-ends[i])
        assert 0<w<1
        cells.append(w)
    def bound(u):
        vals=[(1+(p-1)*u*y).sqrt() for y in ends]
        return sum(x+w*(y-x) for x,y,w in zip(vals,vals[1:],cells))/panels
    return bound

def audit_degree(p,surplus=0):
    W,Wup=root(p)
    lower=lower_function(p,panels=max(40,p))
    used={'Taylor':0,'chords':0,'tangent':0}
    def certify_segment(lo,hi,bulk):
        U=r(lo).union(r(hi))
        if bulk:
            # Both Taylor losses divide by u^2, continuously even at 0.
            slack=(2+U)*(p-2)**2/(2*p*(1+U)*(2+p*U))-r((p-1)**2)/(8*(2*p-3))
            if slack>surplus:
                used['Taylor']+=1
                return
            target=inside(p,U)
        else:
            # Holds up to and including a padded box containing W. Only u<W is needed.
            if tan_div(p,U,W)>surplus:
                used['tangent']+=1
                return
            target=outside(p,U)
        if lower(r(lo))-target>surplus:
            used['chords']+=1
            return
        if hi-lo<Q(1,2**22):
            raise ArithmeticError((p,lo,hi,bulk,target))
        mid=(lo+hi)/2
        certify_segment(lo,mid,bulk)
        certify_segment(mid,hi,bulk)
    certify_segment(Q(0),Q(p-3),True)
    certify_segment(Q(p-3),Wup,False)
    return W,used
def main():
    degrees=DEGREES
    lines=['p\tcritical_c_arb\tdeterminant_edge_c\tTaylor_boxes\tchord_boxes\ttangent_boxes']
    for p in degrees:
        W,used=audit_degree(p)
        c=p/(p+2*W)
        lines.append('\t'.join(map(str,(p,c.str(22),Q(p,3*p-6),*used.values()))))
        print(p,c.str(17),used,flush=True)
    assert len(lines)==97
    # Perturb the strict certification requirements, and run the same verifier.
    try:
        audit_degree(4,surplus=r('0.20'))
    except ArithmeticError as exc:
        print('Shifted comparison fails on a subdivided box:',str(exc)[:160])
    else:
        raise AssertionError('shifted comparison unexpectedly passed')
    (ROOT/'boundaries.tsv').write_text('\n'.join(lines)+'\n')
if __name__=='__main__':main()
