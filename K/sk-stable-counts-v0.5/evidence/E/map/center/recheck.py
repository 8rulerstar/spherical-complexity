"""Second high-precision Taylor cover using the correlation integral for the CDF."""
import csv
from fractions import Fraction as F
from pathlib import Path
from flint import arb as A,acb,arb_series as S,ctx
ctx.prec=142
ctx.cap=14
P=Path(__file__).absolute().parent
def rat(x):
    x=F(x);return A(x.numerator)/x.denominator
pi=A.pi()
def C(x):return (1+(x/A(2).sqrt()).erf())/2
def density(x):return (-x*x/2).exp()/(2*pi).sqrt()
def prob(y,r):
    def fn(a,analytic):
        return (-y*y/(1+a.sin())).exp()
    return C(y)**2+acb.integral(fn,0,r.asin(),rel_tol=1e-20,abs_tol=1e-20).real/(2*pi)
def orth(y,r):
    p0=prob(y[0].lower(),r[0].lower()).union(prob(y[0].upper(),r[0].upper()))
    assert p0>0
    py=2*density(y)*C(y*((1-r)/(1+r)).sqrt())
    pr=(-y*y/(1+r)).exp()/(2*pi*(1-r*r).sqrt())
    return S([p0],prec=y.prec)+(py*y.derivative()+pr*r.derivative()).integral(),py
def fields(t):
    lm=density(t)/C(t); u=t+lm;var=1-lm*u
    e=2*u/(u+(u*u+8*var).sqrt());m=2*e
    inv=u/m;g=(1-inv*inv)/2
    J=(2*C(t)/inv).log()+(m-1-t*lm)/2-e*e
    return e,t*inv-e,g,J
def bound(par,x,order):
    e,l,g,J=par
    q=S([x,1],prec=order)
    l=l+(A('.54')-A('.8')*(e-A('.70')))*q*q
    g=g+(e-1)*q*q
    M=2-2*e+4*e*e
    ans=A(2).log()-4*l*e-2*g*M-2*J
    for r in (q,-q):
        u=1+r
        z=e+(1-e)*r+(e-1)*r*r
        denominator=(1-2*g*u)*(1-2*g*(1-r))
        scale=1-2*g*(1-r*r)
        sig=(scale/denominator).sqrt()
        m=(z+u*l)/(1-2*g*u)
        p,py=orth(m/sig,r/scale)
        logfactor=(2*g*z*z+2*z*l+u*l*l)/(1-2*g*u)-denominator.log()/2+p.log()
        grad=m-2*z+(u/(1-2*g*u))*py/(2*sig*p)
        ans+=-u/2*(u/2).log()-z*z/2+u*logfactor/2+grad*grad/2
    return ans
def accepted(lo,hi):
    tv=S([rat(lo).union(rat(hi)),1],prec=3)
    e,l,g,j=fields(tv)
    dd=2*(j[2]*e[1]-e[2]*j[1])/(e[1]**3)
    if not e[1]>0 or not dd<0:return False
    if g[0].lower()>0:return True
    assert g[0].lower()>-2
    par=(e[0],l[0],g[0].intersection(A(-2).union(A(0))),j[0])
    h=rat('.1')
    a=bound(par,A(0),12)
    trial=a[4]+sum(a[k].upper().max(A(0))*h**(k-4) for k in (6,8,10))
    if not trial<0:return False
    for i in range(7):
        rr=bound(par,rat(F(i,70)).union(rat(F(i+1,70))),13)[12]
        if not rr.is_finite() or not trial+rr.upper().max(A(0))*h**8<0:return False
    return True
def run():
    a,b=F('1.08816'),F('1.870')
    cuts=[a+(b-a)*j/37 for j in range(38)]
    stack=list(reversed(list(zip(cuts,cuts[1:]))));done=[]
    while stack:
        l,h=stack.pop()
        try:ok=accepted(l,h)
        except (ValueError,ZeroDivisionError,ArithmeticError):ok=False
        if ok:done.append((l,h));continue
        assert h-l>F(1,1000000)
        m=(l+h)/2
        stack.extend([(m,h),(l,m)])
    assert done[0][0]==a and done[-1][1]==b and all(x[1]==y[0] for x,y in zip(done,done[1:]))
    print('142-bit correlation integral; order 12; 7 remainder intervals; accepted t intervals',len(done))
    # A feasible pair of independent target marginals in both blocks violates a shifted assertion.
    q=rat('.001');w=(1+q)/2;e=rat('.74');v=2-2*e
    lower=-w*w.log()-(1-w)*(1-w).log()-A(2).log()-(1-q*q).log()/2-v*q*q/(1-q*q)
    assert lower>rat('-.000001')
    t=S([rat('1.8'),1],prec=3);es,_,_,js=fields(t)
    dd=2*(js[2]*es[1]-es[2]*js[1])/(es[1]**3)
    assert dd> -30
    print('FAIL true pair excess <= -0.000001 at e=.74, q=.001; lower=',lower)
    print('FAIL J second derivative <= -30 at t=1.8; computed=',dd)
if __name__=='__main__':
    if not __debug__:raise ValueError('Assertions required')
    run()
