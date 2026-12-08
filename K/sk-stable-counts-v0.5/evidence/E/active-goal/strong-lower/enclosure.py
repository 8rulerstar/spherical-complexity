"""Composite Gaussian integration with outward array operations and certified remainder."""
import math
from functools import lru_cache
import numpy as np
from flint import arb as A,ctx
ctx.prec=135

class I:
    __array_priority__=100
    def __init__(self,l,h=None):self.l=l;self.h=l if h is None else h
    def __add__(self,b):
        b=lift(b);return out(self.l+b.l,self.h+b.h)
    __radd__=__add__
    def __neg__(self):return I(-self.h,-self.l)
    def __sub__(self,b):return self+(-lift(b))
    def __rsub__(self,b):return lift(b)+(-self)
    def __mul__(self,b):
        b=lift(b)
        if np.isscalar(b.l) and b.h==b.l:
            return out(self.l*b.l,self.h*b.h) if b.l>=0 else out(self.h*b.l,self.l*b.h)
        a=self.l*b.l;c=self.h*b.h;d=self.l*b.h;e=self.h*b.l
        return out(np.minimum(np.minimum(a,c),np.minimum(d,e)),np.maximum(np.maximum(a,c),np.maximum(d,e)))
    __rmul__=__mul__
    def inv(self):
        assert np.all(self.l>0) or np.all(self.h<0)
        return out(1/self.h,1/self.l)
    def __truediv__(self,b):return self*lift(b).inv()
    def sq(self):
        mn=np.where((self.l<=0)&(self.h>=0),0,np.minimum(self.l**2,self.h**2))
        return out(mn,np.maximum(self.l**2,self.h**2))
    def exp(self):
        def core(x):
            assert np.max(x)<16
            y=np.maximum(x,-48.)/256
            v=np.ones_like(y)/math.factorial(15)
            for j in reversed(range(15)):v=1./math.factorial(j)+y*v
            for _ in range(8):v=v*v
            return v
        return I(np.where(self.l < -48.,0,core(self.l)*(1-2e-11)),core(self.h)*(1+2e-11))
    def total(self):
        e=2e-15*self.l.size*np.sum(np.maximum(abs(self.l),abs(self.h)))+1e-15
        return out(np.sum(self.l)-e,np.sum(self.h)+e)
    def arb(self):return A(float(self.l)).union(A(float(self.h)))
def out(a,b):return I(a-(1+np.abs(a))*2e-15,b+(1+np.abs(b))*2e-15)
def lift(x):return x if isinstance(x,I) else I(x)
def af(a):
    return I(math.nextafter(float(a.lower()),-math.inf),math.nextafter(float(a.upper()),math.inf))
def vec(a):return I(np.array([x.l for x in a]),np.array([x.h for x in a]))
def col(a):return I(a.l[:,None],a.h[:,None])
def plusrow(a):return a+col(a)
def maxabs(x):return abs(x).upper()
@lru_cache(None)
def plan(btxt,N,J):
    b=A(btxt);span=(9-b)/J;xi=[A.legendre_p_root(N,i,weight=True) for i in range(N)]
    x,w=map(vec,zip(*[(af(b+(j+(t+1)/2)*span),af(w*span/2)) for j in range(J) for t,w in xi]))
    p=((x-af(b)-af(A('2.3'))).sq()-af(A('1.82'))).sq()
    return x,plusrow(x),plusrow(x.sq()),(x-col(x)).sq(),plusrow(p),w*col(w)
def errors(b,r,z,l,g,k,N,J):
    R=A('1.5');rho=maxabs(r);Z=maxabs(z);H=A('1.82');L=A(9)
    den=2*A.pi()*(1-rho**2).sqrt()
    assert g<0 and k>=0 and 0<rho<1
    M=((l*l/(-2*g))-g*R**2+4*k*R**2*(H+2*R**2)+R**2/(2*(1-rho**2))).exp()/den
    span=(L-b)/J
    coef=2*(L-b)**2*(span/R)**(2*N)/((2*N+1)*math.comb(2*N,N)**2)
    c=rho/(1-rho**2)+((2*(L+R)+2*Z)**2+(2*(L+R))**2)/(4*(1-rho)**2)
    uniform=coef*M*(1+L+R)*(1+c)
    y=L-b-A('2.3')
    p=l*L+g*L**2-k*(y*y-H)**2-(L-Z)**2/(2*(1+rho))
    dp=l+2*g*L-4*k*y*(y*y-H)-(L-Z)/(1+rho)
    assert y*y>H and dp < -1 and L>Z and l>0
    C=2+(1+2*Z)**2/(1-rho)**2+1/(1-rho**2)
    scale=(-g/2).sqrt()
    gaussian=A('.5')*(A.pi().sqrt()/scale + 3/scale**2 + 3*A.pi().sqrt()/(2*scale**3)+1/scale**4)
    tail=2*C/den*p.exp()*1366*(l*l/(-2*g)).exp()*gaussian
    return (uniform+tail).upper()
def approx(btxt,r,z,l,g,k,N,J,der):
    # Integral and x-moment, plus r derivatives before normalization.
    x,s,p2,dif,p,weight=plan(btxt,N,J)
    b=A(btxt);err=errors(b,r,z,l,g,k,N,J)
    rho,za,la,ga,ka=map(af,(r,z,l,g,k))
    u=(I(1)+rho).inv();v=(I(1)-rho).inv()
    norm=af(1/(2*A.pi()*(1-r*r).sqrt()))
    sm=(s-2*za).sq()
    expn=-.25*(sm*u+dif*v)+la*s+ga*p2-ka*p
    val=weight*norm*expn.exp()
    integ=lambda t:t.total().arb()+A(0,err)
    den=integ(val);a=integ(val*x);assert den>0
    mean=a/den
    if not der:return den.log(),mean
    score=rho*u*v+.25*(sm*u.sq()-dif*v.sq())
    sc=integ(val*score)/den;msc=integ(val*(x*score))/den
    return den.log(),mean,sc,msc-mean*sc

def basecurvature(btxt,r,e,a,l,g,k,N,J):
    """Second derivative of the fixed canonical dual with trial shift z=e+a*r."""
    z=e+a*r;jc=af(a)
    x,s,p2,dif,p,weight=plan(btxt,N,J);rho,za,la,ga,ka=map(af,(r,z,l,g,k))
    u=(I(1)+rho).inv();v=(I(1)-rho).inv()
    s0=s-2*za;sm=s0.sq()
    norm=af(1/(2*A.pi()*(1-r*r).sqrt()))
    val=weight*norm*(-.25*(sm*u+dif*v)+la*s+ga*p2-ka*p).exp()
    sc=rho*u*v+.25*(sm*u.sq()-dif*v.sq())+jc*s0*u
    sc2=(1+rho.sq())*u.sq()*v.sq()-.5*(sm*u.sq()*u+dif*v.sq()*v)-2*jc*s0*u.sq()-2*jc.sq()*u
    sec=sc2+sc.sq()
    assert abs(r)<A('.1') and abs(a)<A('.5') and abs(z)<A('1.2') and g<A('-.1')
    b=A(btxt);R=A('1.5');H=A('1.82');L=A(9);c=maxabs(r)
    M=(-l*l/(2*g)-g*R**2+4*k*R**2*(H+2*R**2)+R**2/(2*(1-c*c))).exp()/(2*A.pi()*(1-c*c).sqrt())
    span=(L-b)/J
    quad=2*(L-b)**2*((span/R)**(2*N))*M*(L+R+1)*10**6/((2*N+1)*math.comb(2*N,N)**2)
    y=L-b-A('2.3');p9=l*L+g*L*L-k*(y*y-H)**2-(L-abs(z))**2/(2*(1+c))
    assert l+2*g*L-4*k*y*(y*y-H)-(L-abs(z))/(1+c)<-1
    tail=2*400*(10**6)**2*(p9-l*l/(2*g)).exp()
    err=(quad+tail).upper()
    def integ(w):return w.total().arb()+A(0,err)
    den=integ(val);mean=integ(val*x)/den
    s1=integ(val*sc)/den;s2=integ(val*sec)/den
    m1=integ(val*x*sc)/den-mean*s1
    m2=integ(val*x*sec)/den-mean*s2-2*m1*s1
    return -a*a+s1+(1+r)/2*(s2-s1*s1)+(m1-2*a)**2+(mean-2*z)*m2
