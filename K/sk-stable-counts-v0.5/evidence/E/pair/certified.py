"""[구간산술 인증] Direct feasible witnesses with Decimal interval quadrature."""
import csv,math,sys
from pathlib import Path
from decimal import Decimal as D,getcontext,ROUND_FLOOR,ROUND_CEILING
getcontext().prec=52
P=Path(__file__).parent
class I:
    __slots__=('l','u')
    def __init__(self,l,u=None):
        if isinstance(l,I):self.l,self.u=l.l,l.u;return
        self.l=D(l);self.u=self.l if u is None else D(u)
    def __add__(s,b):
        b=I(b);return I((s.l+b.l).next_minus(),(s.u+b.u).next_plus())
    __radd__=__add__
    def __neg__(s):return I(s.u.copy_negate(),s.l.copy_negate())
    def __sub__(s,b):return s+-I(b)
    def __rsub__(s,b):return I(b)+-s
    def __mul__(s,b):
        b=I(b);v=[s.l*b.l,s.l*b.u,s.u*b.l,s.u*b.u]
        return I(min(v).next_minus(),max(v).next_plus())
    __rmul__=__mul__
    def __truediv__(s,b):
        b=I(b)
        if b.l<=0<=b.u:raise ArithmeticError('zero denominator')
        return s*I((D(1)/b.u).next_minus(),(D(1)/b.l).next_plus())
    def __rtruediv__(s,b):return I(b)/s
    def __pow__(s,n):
        if n<0:return 1/(s**(-n))
        if not n:return I(1)
        if n==1:return s
        t=s**(n//2)
        if t.l<=0<=t.u:r=I(0,max(t.l*t.l,t.u*t.u).next_plus())
        else:r=t*t
        return r*s if n%2 else r
    def exp(s):return I(s.l.exp().next_minus(),s.u.exp().next_plus())
    def log(s):return I(s.l.ln().next_minus(),s.u.ln().next_plus())
    def sqrt(s):return I(s.l.sqrt().next_minus(),s.u.sqrt().next_plus())
    def abs(s):return max(abs(s.l),abs(s.u))
    def __repr__(s):
        def directed(x,rounding):
            return x.quantize(D(1).scaleb(x.adjusted()-12),rounding=rounding) if x else x
        return f'[{directed(s.l,ROUND_FLOOR)}, {directed(s.u,ROUND_CEILING)}]'
def sym(x):return I(x.copy_negate(),x)
def atan_inv(n):
    x=I(1)/n;res=I(0);term=x
    for j in range(64):
        res+=term/(2*j+1);term=-term*x*x
    return res+sym((term/129).abs())
pi=16*atan_inv(5)-4*atan_inv(239);normal=1/(2*pi).sqrt()
def phi(t):return normal*(-t*t/2).exp()
def cdf(t):
    # Integrated Taylor polynomial of exp(-x^2/2), with alternating remainder.
    x=t;total=I(0);f=-t*t/2
    for n in range(60):
        total+=x/(2*n+1);x=x*f/(n+1)
    assert f.abs()<D(60)
    return I('.5')+normal*(total+sym((x/121).abs()))
def deriv(t,s,k):
    from math import factorial
    return I(factorial(k-1))/2*((1-s)**(-k)+((-1)**k)*(1+s)**(-k))+((-1)**(k+1))*factorial(k)*t*t/(1+s)**(k+1)
def integrand(t,s):return (-t*t/(1+s)).exp()/((2*pi)*(1-s*s).sqrt())
def pcdf(t,r,n):
    total=I(0);step=I(1)/n
    for j in range(n):
        mid=r*I(2*j+1)/(2*n);span=r*I(D(j),D(j+1))/n
        m=integrand(t,mid);L1=deriv(t,mid,1);L2=deriv(t,mid,2)
        m2=m*(L1**2+L2)
        b1,b2,b3,b4=(deriv(t,span,i) for i in range(1,5))
        m4=integrand(t,span)*(b1**4+6*b1*b1*b2+3*b2*b2+4*b1*b3+b4)
        err=(step**4*r**4*m4/1920).abs()
        total+=step*(m+step**2*r**2*m2/24+sym(err))
    return cdf(t)**2+r*total
def single(a,l,g):
    A=1-2*g;k=a+l;t=k/A.sqrt();p=cdf(t)
    m=k/A+phi(t)/(A.sqrt()*p)
    v=(1-phi(t)/p*(t+phi(t)/p))/A
    J=-a*a/2-A.log()/2+k*k/(2*A)+p.log()
    return J,m,v+m*m
def row(a,r,l,g,n=96):
    u=1+r;v=1-r;vp=u/(1-2*g*u);vm=v/(1-2*g*v);b=a/u+l
    sig=((vp+vm)/2).sqrt();m=b*vp;t=m/sig;rho=(vp-vm)/(vp+vm)
    p=pcdf(t,rho,n)
    pt=2*phi(t)*cdf(t*((1-rho)/(1+rho)).sqrt())/p
    pr=integrand(t,rho)/p
    mean=m+vp*pt/(2*sig)
    ds2=vp*vp+vm*vm
    dt=2*m*vp/sig-t*ds2/(2*sig*sig)
    dr=2*(vp*vp-vm*vm-rho*ds2)/(vp+vm)
    m2=m*m+sig*sig+(pt*dt+pr*dr)/2
    J=-a*a/u-((1-2*g*u)*(1-2*g*v)).log()/2+b*b*vp+p.log()
    return J,mean,m2
def calc(r,n):
    e,q,a,b,l,g,ol,og,lt,gt=(I(r[k]) for k in ('e','q','a','b','l','g','one_l','one_g','one_lower_l','one_lower_g'))
    mu=2*e;M=mu*mu+2-mu;zlog=I(2).log()
    if r['mode']=='weighted':
        t0=I(r['one_t']);tol=I('.000000000001')
        def f(t):
            s=phi(t)/cdf(t);return (1-s*(t+s))/(t+s)**2-(2-mu)/mu**2
        left=t0-tol;right=t0+tol
        assert f(left).l>0 and f(right).u<0
        t=I(left.l,right.u);sigma_inv=(t+phi(t)/cdf(t))/mu
        ol=l=t*sigma_inv-e;og=g=(1-sigma_inv*sigma_inv)/2
        assert og.u<0
    J,m,m2=single(e,ol,og)
    can=zlog-e*e/2+J
    oneup=can+(m-mu)**2/2-ol*mu-og*M
    # Strict one-state primal lower for the threshold controls.
    jt,mt,vt=single(e,lt,gt);c=mu/mt
    assert (c*c*vt).u<M.l
    onebase=zlog-e*e/2+jt-lt*mt-gt*vt
    onelow=onebase+c.log()-(c*c-1)*(e*e+vt-2*e*mt+e*e)/2
    w=(1+q)/2;v=1-w
    jp,mp,sp=row(a,q,l,g,n);jm,mm,sm=row(b,-q,l,g,n)
    h=zlog-w*w.log()-v*v.log()
    supcorr=((mp-2*a)**2+(mm-2*b)**2)/2
    if r['mode']=='weighted':
        canpair=h-(a*a+b*b)/2+w*jp+v*jm
        diff=canpair-2*(can+(m-mu)**2/2)
        assert diff.l>0
        # The test uses a pair evaluated at these shifts vs the true canonical rate.
        bad={'0.69':'.00004','0.7':'.00055','0.72':'.002','0.74':'.0037'}[r['e']]
        assert (canpair+supcorr-2*can).u<D(bad)
        return [onelow.l,oneup.u,'','','',diff.l,(canpair-2*can).u,(canpair+supcorr-2*can).u,'PASS',bad,'FAIL']
    m=w*mp+v*mm;m2=w*sp+v*sm;c=mu/m;scaled=c*c*m2
    assert scaled.u<M.l
    # Hard primal. Nonnegative quadratic expectation is bounded by its largest kernel eigenvalue.
    base=h-(a*a+b*b)/2+w*(jp-2*l*mp-2*g*sp)+v*(jm-2*l*mm-2*g*sm)
    Q=I(0,(2*(w*(sp-2*a*mp+a*a)+v*(sm-2*b*mm+b*b))/(1-q)).u)
    primal=base+2*c.log()-(c*c-1)*(a*a+b*b+Q)/2
    lo=(primal-2*oneup).l;up=(primal-2*onelow).u
    hardup=h-(a*a+b*b)/2+w*jp+v*jm+supcorr-2*l*mu-2*g*M
    assert g.u<=0
    full_upper=(hardup-2*onelow).u
    if r['mode']=='hard-negative':assert full_upper<0
    else:assert lo>0
    bad=M-I('.000002')
    assert scaled.l>bad.u
    return [onelow.l,oneup.u,scaled.l,scaled.u,M.l,lo,up,full_upper,'PASS','variance cap reduced by .000002','FAIL']
def go():
    with (P/'witness-spec.csv').open() as f:rows=list(csv.DictReader(f))
    with (P/'certificate.csv').open('w') as f:
        wr=csv.writer(f);wr.writerow(['level','e','q','mode','single_lower_or_dual_lower','single_upper','scaled_second_lo','scaled_second_hi','second_cap','excess_lower','trial_excess_upper','true_excess_upper','claim','tightened_control','control'])
        for r in rows:
            val=calc(r,128)
            wr.writerow(['[구간산술 인증]',r['e'],r['q'],r['mode'],*val])
            print('[구간산술 인증]',r['e'],r['q'],r['mode'],'excess in',I(val[5],val[7]),'PASS, tightened control FAIL',flush=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable Python assertions.')
    go()
