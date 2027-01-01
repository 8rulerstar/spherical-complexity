# Auffinger-Zhou arXiv:2209.03866, Theorem "2RSB" (source p+s_combo lines 1410-1419): xi = lam x^p + (1-lam) x^s is 2RSB at zero temperature
# iff there are q in (0,1), z2>0 with f1=f2=0 (eqs f1,f2, lines 1373-1381) and xi'(1)q/xi'(q) < 1+z2 < (xi'(1)-xi'(q))/(xi''(q)(1-q)).
# Here: our family normalized to xi(1)=1; compare q with p_b^+ (T=0 end) of the manuscript.
import sys
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib import *
mp.dps=40
def run(a,rho,b):
    a=mpf(a);rho=mpf(rho);b=mpf(b)
    c=(1-rho)/a+rho/b
    xi=lambda q:((1-rho)/a*q**a+rho/b*q**b)/c
    x1=lambda q:((1-rho)*q**(a-1)+rho*q**(b-1))/c
    x2=lambda q:((1-rho)*(a-1)*q**(a-2)+rho*(b-1)*q**(b-2))/c
    def f1(q,z):
        A=x1(1)-x1(q)
        return -(q*x1(q)-xi(q))*(1-q)*(1+z)/A - q*q*log(q*A/((1+z)*x1(q)*(1-q))) + q*q - 2*xi(q)*q/x1(q) + xi(q)*q*q*A/((1+z)*x1(q)**2*(1-q))
    def f2(q,z):
        return (1-q)*(x1(1)-x1(q))*((1+z)/z**2*log(1+z)-1/z)+x1(q)*(1-q)-1+xi(q)
    eT,ed=ends(a,rho,b,mpf('0.01'))
    d=data(a,rho,b,1-eT)
    # guess for z2 from manuscript data: try a few candidates
    best=None
    for z0 in [d['t']/d['m']-1, d['beta']/d['b0']-1, 1/d['al']-1+mpf('0.1'), (1-d['u'])/d['u'], 1/d['u']-1, mpf(1), mpf(10), mpf(100)]:
        try:
            s=findroot(lambda q,z:(f1(q,z),f2(q,z)),(1-eT,z0),tol=1e-25,maxsteps=60)
            q,z=s[0],s[1]
            if 0<q<1 and z>0: best=(q,z,z0); break
        except Exception as e: pass
    lam=((1-rho)/a)/c
    print(f"a={a} rho={rho} b={b}: lam_AZ={mp.nstr(lam,12)} (1-lam)*b={mp.nstr((1-lam)*b,8)}  p_b^+={mp.nstr(1-eT,15)} n(T=0)={mp.nstr(d['n'],6)}")
    if best is None: print("   no root found"); return
    q,z,z0=best
    L=x1(1)*q/x1(q); U=(x1(1)-x1(q))/(x2(q)*(1-q))
    dq=data(a,rho,b,q)
    # zero-temperature 2RSB measure: nu = k1 on [0,q), k2 on [q,1), Delta at 1 ; z1 from eq4
    z1=q*(x1(1)-x1(q))/(x1(q)*(1-q))-1-z
    print(f"   AZ root q={mp.nstr(q,15)} z2={mp.nstr(z,10)} z1={mp.nstr(z1,10)}  q-p_b^+={mp.nstr(q-(1-eT),5)}  T(q)={mp.nstr(dq['T'],5)}")
    print(f"   window: lower={mp.nstr(L,10)} < 1+z2={mp.nstr(1+z,10)} < upper={mp.nstr(U,10)} : {'2RSB (AZ Thm)' if L<1+z<U else 'NOT in window'}")
    print(f"   manuscript data at q: beta/b0={mp.nstr(dq['beta']/dq['b0'],10)} t/m={mp.nstr(dq['t']/dq['m'],10)} 1/u={mp.nstr(1/dq['u'],10)}")
    # Psi and S of AZ
    X1,X2=x1(1),x2(1)
    Psi=-(X1-1)/X2-log(X2/X1)+1-2/X1+X2/X1**2
    print(f"   Psi(lam)={mp.nstr(Psi,8)} (>0: not 1RSB side)")
for arg in sys.argv[1:]:
    a,rho,b=arg.split(',')
    run(a,rho,b)
