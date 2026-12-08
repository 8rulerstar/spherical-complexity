"""Exact and directed checks for the marked pair function at total contact."""
from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path
import json, sys
from time import perf_counter
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"pairs"))
from fixed import I, Interval, UNIT, atanh_ratio, log_pos
from identities import Poly

ONE, ZERO=I(1),I(0)
def log_geom(x):
    # -log(1-x)/x, analytic at zero.
    assert x.lo>=0 and x.hi<UNIT
    n=39
    tail=1/((n+1)*(1-x))
    step=Interval(0,tail.hi)
    for k in range(n-1,-1,-1):
        step=I(F(1,k+1))+x*step
    return step

def exp_neg(y):
    assert y.lo>=0 and y.hi<5*UNIT
    n=48
    tail=1/(1-y/(n+1))
    step=Interval(UNIT,tail.hi)
    for k in range(n,0,-1):
        step=1+y*step/k
    return 1/step

def cubic(r, branch="all"):
    # r=1/p, q=1-3r, a=p*u. Algebraic cancellation in B and log(t).
    q=1-3*r; x=q.sq()
    t=exp_neg(3*(1-2*r)*log_geom(3*r))
    B=(1-t)/(6-9*r); C=t/(1+x*t); w=(1+x)/2
    beta=-(1-2*r).sq()/2 if branch=="all" else -(1-4*r+5*r.sq())/4
    return x*(r.sq()*B*(t-F(3,4))+r*B.sq()*(w+x*(t-3))
              +B.sq()*B*(w.sq()-4*x.sq()/3)+C*(beta+B*w).sq())

class Witness(Exception):
    pass

def cover(f,lo,hi,threshold):
    stack=[(lo,hi)]
    leaves=[]
    while stack:
        l,r=stack.pop(); result=f(I(l,r))
        if result.lo>I(threshold).hi:
            leaves.append([l,r,result.lo])
            continue
        m=(l+r)/2
        point=f(I(m))
        if point.hi<I(threshold).lo:
            raise Witness(m,point)
        assert r-l>F(1,2**35),(l,r,result.lo)
        stack.extend([(l,m),(m,r)])
    leaves.sort()
    assert leaves[0][0]==lo and leaves[-1][1]==hi
    assert all(a[1]==b[0] for a,b in zip(leaves,leaves[1:]))
    return leaves

def upper_log_sign(p,q):
    # Δ >= M/D due to atanh(zeta) <= zeta+zeta^3/[3(1-zeta²)].
    r=F(1,p); x=q*q; t=q**(p-2)
    B=r*(1-t)/(1-x); C=t/(1+x*t); W=2/(1+x)
    a=Poly(0,1)
    vden=(1+r*a)*(1+r*a)
    loss=x*a*B*(2+r*(1+t)*a)
    den=2*vden+loss
    cost_n=loss*(3*den*den-2*loss*loss)
    cost_d=3*den*(den*den-loss*loss)
    y=(2+r*a)*(2+a)*F(1,2)
    z=(2+r*a)*(1+(2*r-2*r*r)*a)
    g=(1+r*a)*(2+a)
    n=W*a*B*y*y + W*a*C*(y-z)*(y-z)+a*a*B*C*z*z
    d=(W+a*(B+C))*g*g
    m=x*n*cost_d-d*cost_n
    assert tuple(m[:3])==(0,0,0)
    return Poly(*m[3:]), d*cost_d

def bernstein(P, end):
    n=len(P)-1
    return tuple(sum(P[i]*end**i*F(comb(k,i),comb(n,i)) for i in range(k+1)) for k in range(n+1))

def evaluate(P,x):
    v=F(0)
    for a in reversed(P): v=a+x*v
    return v

def exact_window(end):
    P,D=upper_log_sign(12,F(3,4))
    coeff=bernstein(P,end)
    if min(coeff)<=0:
        for k in range(1,65):
            pt=end*k/64
            if evaluate(P,pt)<0:
                raise Witness(pt,evaluate(P,pt))
        raise ValueError("Bernstein lower test inconclusive")
    return min(coeff)/max(bernstein(D,end))

def direct(p,u,q,branch="all"):
    """Original symmetric covariance, exactly rational until its one logarithm."""
    r=F(1,p); x=q*q; t=q**(p-2)
    A=1+u; h=1+u*t
    P=A+(1-x)*(1+(p-1)*u*t)-x*h
    d1=(1+x)/2; d2=(u/p)*(1+x*t)
    S11=d1-(1-x)*x/P; S12=-(1-x)*x*u*t/P
    S22=d2-(1-x)*x*(u*t)**2/P; det=S11*S22-S12**2
    assert det>0 and P>0
    y=(2+u)/(2*(1+u))
    if branch=="all":
        z=I(u*(2+u)*(p+(2*p-2)*u)/(p*(1+u)*(2+p*u)))
    else:
        z=2*(I(1+(p-1)*u).sqrt()-y)/p
    y=I(y)
    exponent=2*y.sq()+(p/u)*z.sq()-(S22*y.sq()-2*S12*y*z+S11*z.sq())/det
    v=(1-x*h**2/A**2)/(1-x)
    t=I((v-1)/(v+1))
    return exponent-t*atanh_ratio(t,terms=40)

def main():
    start=perf_counter()
    leaves=cover(cubic,F(0),F(1,12),F(".0001"))
    assert len(leaves)>1
    try: cover(cubic,F(0),F(1,12),F(".0002"))
    except Witness as e: print("Incorrect cubic floor .0002 rejected", e.args[0])
    else: raise AssertionError
    end=F(6,100)
    factor=exact_window(end)
    assert factor>F(".00003")
    try: exact_window(F(1,3))
    except Witness as e: print("Changed interval rejected by negative rational lower numerator", e.args[0])
    else: raise AssertionError
    # Check the changed finite parameter actually reverses the target sign, too.
    opposite=direct(12,F(1,36),F(3,4))
    assert opposite.hi<0
    print("p=12, a=1/3: true excess negative, upper",float(F(opposite.hi,UNIT)))
    e=direct(12,F(1,250),F(3,4))
    maxima=direct(12,F(1,250),F(3,4),"max")
    assert e.lo>I("0.000000005").hi and maxima.hi<0
    u=F(1,250); p=12; y=(2+u)/(2*(1+u))
    z=u*(2+u)*(p+(2*p-2)*u)/(p*(1+u)*(2+p*u))
    V=1+(p-1)*u; radial=2*y+p*z
    assert radial**2<4*V
    J=log_pos(I(V/(1+u)))/2+radial**2/(4*V)-y*y-p*z*z/(2*u)
    assert J.lo>I(".00000367278").hi and J.hi<I(".00000367280").lo
    print("p=12 witness one-point contact exponent",float(F(J.lo,UNIT)),float(F(J.hi,UNIT)))
    report={"cubic_leaves":[[str(l),str(r),v] for l,r,v in leaves],
            "scale_bits":120, "p12_interval_a":[0,str(end)],"exact_Bernstein_factor":str(factor),
            "p12_point_Delta_all":[str(F(e.lo,UNIT)),str(F(e.hi,UNIT))],
            "p12_point_Delta_max":[str(F(maxima.lo,UNIT)),str(F(maxima.hi,UNIT))]}
    (Path(__file__).parent/'obstruction-ledger.json').write_text(json.dumps(report,indent=1)+"\n")
    print("For all p>=12, q=1-3/p, cubic in a=p*u >", min(float(F(v,UNIT)) for _,_,v in leaves),len(leaves),"closed cells")
    print("For p=12 and 0<a<=.06, q=.75, Delta/a^3 >",float(factor))
    print("p=12, u=.004, q=.75: all excess",float(F(e.lo,UNIT)),float(F(e.hi,UNIT)), "maxima",float(F(maxima.lo,UNIT)),float(F(maxima.hi,UNIT)))
    print("Elapsed",perf_counter()-start)
if __name__=='__main__':
    assert __debug__
    main()
