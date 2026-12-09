# K(c,p) = D'(E_t)^3/(6 V_y(E_t)^3): closed tau-parametrisation (b=0), high precision.  [수치만, mpmath]
# tau-chart (certify-even/PROOF.md 5.1): s=phi/Phi(tau), u=tau+s, A=xi'(1)=c+(1-c)p/2, R=sqrt(A)u,
#   2y2+p yp = R,  -2(1-c)y2 + 2c yp = c(1-c) s (p-2)/sqrt(A)   (optimality, multiplied by c(1-c): analytic at c=1)
#   e=y2+yp, hbar=2y2/sqrt(c), V_y = 1-(c/A) s u, D = hbar+V_y-2.
# Usage: OMP_NUM_THREADS=1 python3 -B calc/cubic_coef.py
import os
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"): os.environ[k]="1"
import mpmath as mp
mp.mp.dps=50
def sfun(t): return mp.npdf(t)/mp.ncdf(t)
def chart(tau,c,p):
    s=sfun(tau); u=tau+s; A=c+(1-c)*mp.mpf(p)/2; S0=mp.sqrt(A); R=S0*u
    rhs=c*(1-c)*s*(p-2)/S0
    y2=(2*c*R-p*rhs)/(4*A); yp=(2*rhs+2*(1-c)*R)/(4*A)
    e=y2+yp; hb=2*y2/mp.sqrt(c); Vy=1-(c/A)*s*u
    return e,hb,Vy
def D(tau,c,p): e,hb,Vy=chart(tau,c,p); return hb+Vy-2
def K(c,p,tau0=mp.mpf('1.25')):
    tt=mp.findroot(lambda t:D(t,c,p),tau0)
    e,hb,Vy=chart(tt,c,p)
    Dt=mp.diff(lambda t:D(t,c,p),tt); et=mp.diff(lambda t:chart(t,c,p)[0],tt)
    Dp=Dt/et
    return Dp**3/(6*Vy**3), dict(tau=tt,Et=e,Vy=Vy,Dprime=Dp,hb=hb)
if __name__=="__main__":
    # SK reference (c=1): e_c, D'(e_c), cubic coefficient (manuscript: 14.40609703287438975...)
    for p in (3,4,6):
        k1,d1=K(mp.mpf(1),p)
        print("c=1 p=%d tau_c=%s E_t=%s V=%s D'=%s K=%s"%(p,mp.nstr(d1['tau'],20),mp.nstr(d1['Et'],20),mp.nstr(d1['Vy'],15),mp.nstr(d1['Dprime'],15),mp.nstr(k1,25)),flush=True)
    for (c,p) in [(0.999,3),(0.99,3),(0.9,3),(0.8,3),(0.9,4),(0.8,4),(0.9,6),(0.8,6),(0.6,6)]:
        k,d=K(mp.mpf(c),p)
        print("c=%s p=%d tau_t=%s E_t=%s V_y=%s D'=%s K=%s"%(c,p,mp.nstr(d['tau'],16),mp.nstr(d['Et'],12),mp.nstr(d['Vy'],10),mp.nstr(d['Dprime'],10),mp.nstr(k,12)),flush=True)
    # c-derivative at c=1: K(c,p) is analytic in c across c=1 in this chart; central and one-sided (c<1) differences
    for p in (3,4,5,6,8):
        f=lambda c:K(c,p)[0]
        dc=mp.diff(f,mp.mpf(1))
        h=mp.mpf('1e-12'); left=(f(mp.mpf(1))-f(1-h))/h; left2=(4*(f(1)-f(1-h/2))/(h/2)-(f(1)-f(1-h))/h)/3
        print("p=%d dK/dc|_{c=1}=%s  one-sided(c<1,Richardson)=%s"%(p,mp.nstr(dc,20),mp.nstr(left2,15)),flush=True)
