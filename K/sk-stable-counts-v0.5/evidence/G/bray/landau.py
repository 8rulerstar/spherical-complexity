"""Replica polynomial identities, integer-replica verification and two critical formulas."""
from fractions import Fraction
from itertools import product
from math import comb
import mpmath as mp
import sympy as sp

A,u,x = sp.symbols("A u x")
landau=(x-1)*A*u**2/4+(x-1)*(x-2)*u**3/6
st=A/(2-x)
deficit=sp.factor(-landau.subs(u,st))
assert sp.simplify(sp.diff(landau,u).subs(u,st))==0
assert sp.simplify(deficit-(1-x)*A**3/(12*(2-x)**2))==0
assert sp.simplify(sp.diff(deficit,x)+A**3*x/(12*(2-x)**3))==0
assert sp.simplify(deficit.subs(x,0)-A**3/48)==0
for n in range(2,9):
    traces = [(sum(s)**2-n)//2 for s in product((-1,1),repeat=n)]
    quad=Fraction(sum(t**2 for t in traces),2*len(traces))
    cubic=Fraction(sum(t**3 for t in traces),6*len(traces))
    assert quad==Fraction(comb(n,2),2) and cubic==comb(n,3)
    if n==4: assert cubic!=Fraction(comb(n,3),2)
print("finite-n sign trace n=2,...,8 and perturbed triangle weight checked")
print("block defect",deficit,"RS",deficit.subs(x,0))

# The amplitude and Gaussian shifts implementing the field variable change.
q,k,h,c,y=sp.symbols("q k h c y")
th=y/2
t=k+th
a=h+q*th
w=c+2*th*h+q*th**2
Delta=1-q
diff=-th*(k-h)-Delta*th**2/2-(k-h)**2/(2*Delta)
F_hard=-t*t/2-w/2+(1-x)*(a*a+q*w)/2+diff
F_dcl=-k*k/2-y*k-y*y/4-(k-h)**2/(2*Delta)-c/2+(1-x)*(h*h+q*c+2*y*q*h+y*y*q*q/2)/2
assert sp.simplify(F_hard-F_dcl)==0
wrong=F_hard+(th*h)*q
assert sp.simplify((wrong-F_dcl).subs({th:1,h:1,q:sp.Rational(1,3),y:2}))!=0
print("Gaussian outer shear and all polynomial constants agree (DCL F3).")

mp.mp.dps=75
phi=lambda z: mp.exp(-z*z/2)/mp.sqrt(2*mp.pi)
Phi=lambda z: mp.erfc(-z/mp.sqrt(2))/2
r=lambda z:phi(z)/Phi(z)
def ev(t):
    m=t+r(t)
    return m/2,1-r(t)*m
t=mp.findroot(lambda t:sum([2*ev(t)[0],ev(t)[1]])-2,1)
e,v=ev(t)
def V(e):
    return ev(mp.findroot(lambda z:ev(z)[0]-e,t))[1]
lam=lambda ee:ee+mp.sqrt(V(ee)+ee**2-1)
coef=mp.diff(lambda z:1-1/lam(z)**2,e)**3/48
print("ec",mp.nstr(e,63),"vc",mp.nstr(v,63))
print("RS cubic using soft-eigenvalue derivative",mp.nstr(coef,63))
# Independent direct positive half-line moments, with no CDF or inverse Mills ratio.
def moments(z):
    unnorm=lambda x: mp.exp(-(x-z)**2/2)
    norm=mp.quad(unnorm,[0,1,mp.inf])
    ev=lambda f:mp.quad(lambda x:f(x)*unnorm(x),[0,1,mp.inf])/norm
    m=ev(lambda x:x)
    return m,ev(lambda x:(x-m)**2),ev(lambda x:(x-m)**3)
z=mp.findroot(lambda z:sum(moments(z)[:2])-2,(mp.mpf("1.08"),mp.mpf("1.10")))
m,ss2,ss3=moments(z)
dprime=2+2*ss3/ss2
via_moments=(dprime/ss2)**3/6
print("half-line moments and exact triangle",mp.nstr(via_moments,63))
assert abs(e-m/2)<mp.mpf("1e-64") and abs(coef-via_moments)<mp.mpf("1e-63")
assert 14.40609<coef<14.40611 and not 14.40611<coef<14.40613
