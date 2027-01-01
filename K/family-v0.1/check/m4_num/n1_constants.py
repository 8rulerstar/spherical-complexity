# Recompute constants quoted in the manuscript: c3.tex:287-294 table, c1.tex:110,130, data.tex:325, assembly table last column limit
from core import *
mp.mp.dps = 40
psi = lambda k, w: mp.log(1-2*k)/2 + k + w*k*k
print("a  u_a  w  kappa*  kappa_a  psi(-kappa_a)  psi(1/5)  negzero   [c3.tex:287-294]")
for a in [3,4,5,6,8,10,20,100]:
    u = ua(a); w = (a-1)*u; ks = (1-w)/(2*w); ka = min(mpf(1)/4, ks)
    # negative zero: psi<0 just left of 0 ... psi increasing on [-k*,0], psi(-inf)->+inf ; zero is left of -k*
    lo = -ks; hi = -ks
    while psi(lo, w) < 0: lo *= 2
    z = mp.findroot(lambda k: psi(k, w), (lo, hi), solver='anderson')
    print(a, mp.nstr(u,8), mp.nstr(w,7), mp.nstr(ks,6), mp.nstr(ka,6), mp.nstr(psi(-ka,w),5), mp.nstr(psi(mpf(1)/5,w),5), mp.nstr(z,5))
print("psi(-0.2) a=3,4,5,8:", [mp.nstr(psi(mpf(-1)/5,(a-1)*ua(a)),6) for a in (3,4,5,8)], " psi(0.2):", [mp.nstr(psi(mpf(1)/5,(a-1)*ua(a)),6) for a in (3,4,5,8)])
print("\nE_0(a)=(1+w)/sqrt(a u_a), u_th(a)   [c1.tex:110]")
for a in [3,4,10]:
    u = ua(a); w=(a-1)*u
    print(a, mp.nstr((1+w)/mp.sqrt(a*u),6), mp.nstr(mp.sqrt(2*mpf(a-1)/(a-2)*mp.log(a-1)),6))
print("\nrho*t_a (limit of -eps*sigma_tau) [assembly table]:")
for a,rho in [(3,0.5),(4,0.6),(5,0.2),(8,0.8)]:
    rho=mpf(rho); print(a, rho, mp.nstr(rho*mp.sqrt(ua(a)/(1-rho)),5), ' -(1-w)/2 =', mp.nstr(-(1-(a-1)*ua(a))/2,5))
a,rho=5,mpf('0.2'); tmin = mp.e*(1-rho)/(8*mp.sqrt(2)*a)
print("\n100/(rho t_min^2) for (5,0.2) [data.tex:325, claim > 3e5]:", mp.nstr(100/(rho*tmin**2),6))

# Q_a^u(r) from the closed form in c1.tex (general exponent is degenerate for a pure model: Euler relation).
# Q = 1/2 log((1-r^2)/(1-r^(2a-2))) + u^2 g0(r), g0 = 1 - D1/D2   (c1.tex:62-76, 119-126)
def g0(a, r):
    D1=1-r**a+(a-1)*r**(a-2)*(1-r**2); D2=1-r**(2*a)+(a-1)*r**(a-2)*(1-r**2)-r**(2*a-2)*(1-r**2)
    return 1-D1/D2
def Q(a,u,r): return mp.log((1-r**2)/(1-r**(2*a-2)))/2 + u*u*g0(a,r)
print("\nsup_r Q_a^{E_0}(r)/r^2 (grid 2000) and r->1 [c1.tex:130: -0.00337,-0.0128,-0.0248]")
for a in [3,4,5,8]:
    u = ua(a); w=(a-1)*u; E0=(1+w)/mp.sqrt(a*u)
    vals=[(Q(a,E0,mpf(i)/2000)/(mpf(i)/2000)**2, mpf(i)/2000) for i in range(1,2000)]
    best=max(vals)
    print(a,'sup on grid',mp.nstr(best[0],5),'at r=',mp.nstr(best[1],4),' Q(1-1e-12)=',mp.nstr(Q(a,E0,1-mpf(10)**-12),5))
    uth=mp.sqrt(2*mpf(a-1)/(a-2)*mp.log(a-1)); r0=min(mpf(1)/2, 9/(64*uth**2))
    print("   Q^{u_th} max over grid (should be <0):", mp.nstr(max(Q(a,uth,mpf(i)/2000) for i in range(1,2000)),4),
          " c(a,E_0) =", mp.nstr(min(mpf(1)/4,(uth**2-E0**2)*g0(a,r0)),4), "[a=4: about 2.5e-7]")
