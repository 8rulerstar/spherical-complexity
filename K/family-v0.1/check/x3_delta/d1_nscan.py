# (C0)-(C3) of [E] near n = 1 on the near branch.  usage: d1_nscan.py a rho b
# Uses the independent implementation of another reviewer: 33-family/m4_num/core.py, c3.py (read only, imported).
# Own parts: point finder in n (both sides of 1), identity residuals, feasible-point lower bound for U0 at n>1,
# limit prediction for n>1.
import sys, time
import os as _os;_ROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))+'/'
sys.path.insert(0, _ROOT+'m4_num')
from core import *
from c3 import *
t00 = time.time()
a = int(sys.argv[1]); rho = mpf(sys.argv[2]); b = int(float(sys.argv[3]))
NS = ['0.9', '0.99', '0.999', '0.9999', '1', '1.0001', '1.001', '1.01', '1.05']
if len(sys.argv) > 4: NS = sys.argv[4].split(',')
ns = lambda x, k=5: mp.nstr(x, k)
mp.mp.dps = 40
M = Model(a, rho, b); u_ = ua(a); w = (a-1)*u_; ta = mp.sqrt(u_/(1-rho))
g = ta*mp.sqrt(rho/b)
psi = lambda k: mp.log(1-2*k)/2 + k + w*k*k
ka = min(mpf(1)/4, (1-w)/(2*w))
print(f"# a={a} rho={ns(rho,4)} b={b} w={ns(w,6)} t_a={ns(ta,6)} kappa_a={ns(ka,5)} psi(-ka)={ns(psi(-ka),5)} psi(.2)={ns(psi(mpf(1)/5),5)} -(1-w)/2={ns(-(1-w)/2,5)}")
print("# cols: n | R | T | (T-Tinf)R | eps*sig_tau | t2v | gap=(y-2sqrtB)/sqrtB | c(h,lam) | T6ref-T [pred -omt(n) if n>1] | dT6/dy'*sqrtB at ref [pred min(n,1/n)-n]"
      " | maxL1/q^2 | maxL2 (grid) | maxL2/c^2 | L2(c->1) [-om(n)-T] | U1-T | U2-T | U0(k=p)-T [pred] | feasible LB at k=p | max_k (U0-T)/kappa^2 | verdict")
def omt(n): return n*n/2 - 1/(2*n*n) - 2*mp.log(n)
def Th1(Y):
    Y = abs(Y)
    if Y <= 2: return Y*Y/4 - mpf(1)/2
    z = 2/(Y + mp.sqrt(Y*Y-4)); return z*z/2 - mp.log(z)
def pred_U0(n):
    # limit b->infty of U0(kappa=0) - T for n>1: maximize over dY with eta=0 (constraint c>=0 active)
    if n <= 1: return mpf(0), mpf(0)
    Yn = n + 1/n
    G = lambda Y: Th1(Y) - Th1(Yn) - Yn*(Y-Yn) - (Y-Yn)**2/2 - w*(mpf(1)/2 - (Y-Yn)/(n*w))**2 + w/4
    Ys = (1/n + 2*Yn/(n*n*w))/(mpf(1)/2 + 2/(n*n*w))
    if Ys > 2:  # optimum outside the bulk: solve numerically
        Ys = mp.findroot(lambda Y: mp.diff(G, Y), (mpf(2)+Yn)/2)
    return G(Ys) - omt(n), Ys
for nt_s in NS:
    nt = mpf(nt_s); mp.mp.dps = 40; M = Model(a, rho, b)
    eps = find_p(M, lambda e: data(M, 1-e).n - nt, g/4, 4*g, 120)
    p = 1 - eps; dps = set_dps_for(b, p); M = Model(a, rho, b)
    eps = mp.findroot(lambda e: data(M, 1-e).n - nt, (eps*(1-mpf(10)**-20), eps*(1+mpf(10)**-20)), solver='secant', tol=mpf(10)**(-2*dps+20), maxsteps=12, verify=False)
    if nt == 1:   # make sure n<=1 side is used at the end point (branch of Theta is continuous anyway)
        pass
    p = 1 - eps; d = data(M, p); n = d.n; R = d.R; sp = mp.sqrt(p)
    Tinf = mp.log(R)/2 - mpf(1)/2 - 1/(2*n*n) - mp.log(n) - w/4
    st = sigma_tau(M, d)
    gap = (d.y - 2*mp.sqrt(d.B))/mp.sqrt(d.B)
    c0 = c1pt(M, p, d.h, d.lam)
    Tref = T6(M, p, d.E, d.y, p, d.h, sp*d.lam, 0)[0]
    hy = mp.sqrt(d.B)*mpf(10)**(-dps//4) * max(gap, mpf(10)**-20) if gap > 0 else mp.sqrt(d.B)*mpf(10)**(-dps//4)
    # one-sided-safe derivative in y' (both sides, report both when they differ)
    Tp = T6(M, p, d.E, d.y+hy, p, d.h, sp*d.lam, 0)[0]; Tm = T6(M, p, d.E, d.y-hy, p, d.h, sp*d.lam, 0)[0]
    dyp = (Tp-Tref)/hy*mp.sqrt(d.B); dym = (Tref-Tm)/hy*mp.sqrt(d.B)
    # C1 (independent of n except through p)
    rs = [mpf(i)/12 for i in range(1, 12)] + [1-mpf(10)**-j for j in (2, 4, 8)] + [mpf(10)**-j for j in (2, 4)]
    b1 = max(L1(M, d, sg*r*p)/(r*p)**2 for r in rs for sg in (1, -1))
    # C2
    base = L2base(M, d)
    cs = [sg*mpf(i)/16 for i in range(1, 16) for sg in (1, -1)] + [sg*mpf(10)**-j for j in (2, 3) for sg in (1, -1)] + [-(1-mpf(10)**-4)]
    cs += [1 - mp.exp(mp.log(mpf(10)**-5) + (mp.log(min(R/45, mpf(60))) + 5*mp.log(10))*i/24)/R for i in range(25)]
    v2 = [(L2(M, d, p+eps*c, base), c) for c in cs]
    m2 = max(v2); m2c = max((v/c**2, c) for v, c in v2)
    vend = L2(M, d, p + eps*(1-mpf(10)**-12/R), base)
    om = 1/(4*n*n) + mp.log(n) - n*n/4
    # C3
    s1 = Pair(M, d, p - ka*eps); r1 = s1.sup_box(-1); s2 = Pair(M, d, p + eps/5); r2 = s2.sup_box(+1)
    U1 = r1[0]-d.T if r1 else mp.nan; U2 = r2[0]-d.T if r2 else mp.nan
    pr, Ys = pred_U0(nt)
    start = None
    if nt > 1:
        x0 = [mp.sqrt(d.B)*Ys, d.h, d.lam, mpf(0)]; s0 = Pair(M, d, p)
        g0, _ = s0.grad_hess(x0); start = (x0, g0[1]/d.b0)
        LB = s0.F(x0) - d.T      # feasible point: c(h,lam)=0, mu=lam>2sqrt v, y' free => rigorous lower bound for U0 - T
    else:
        LB = Tref - d.T
    v0, x0_, th0, info0 = U0_at(M, d, p, start)
    cv0 = c_fun(M, d, x0_[1], x0_[2])[0]
    worst = None
    for kap in [-ka, -ka/2, -ka/8, mpf(1)/40, mpf(1)/10, mpf(1)/5]:
        st_k = None
        if nt > 1: st_k = ([x0_[0], x0_[1], x0_[2], mpf(0)], th0)
        v, x, th, info = U0_at(M, d, p + kap*eps, st_k)
        val = (v - d.T)/kap**2
        if worst is None or val > worst[0]: worst = (val, kap, info)
    U0p = v0 - d.T
    ok0 = (d.T > 0) and (d.b0 > 0) and (st < 0) and (d.t2v < 1) and (n < 1)
    ok = f"C0={'Y' if ok0 else 'N'}(n<1:{'Y' if n<1 else 'N'}) C1={'Y' if b1<=0 else 'N'} C2={'Y' if m2[0]<=0 else 'N'} C3={'Y' if (U1<=0 and U2<=0 and worst[0]<=0 and U0p<=mpf(10)**(-dps//3)) else 'N'}"
    print(f"{nt_s} | {ns(R,5)} | {ns(d.T,5)} | {ns((d.T-Tinf)*R,4)} | {ns(eps*st,5)} | {ns(d.t2v,5)} | {ns(gap,3)} | {ns(c0,2)} | {ns(Tref-d.T,3)} [{ns(-omt(n) if n>1 else 0,3)}] | {ns(dyp,3)}/{ns(dym,3)} [{ns(min(n,1/n)-n,3)}]"
          f" | {ns(b1,4)} | {ns(m2[0],3)}@c={ns(m2[1],3)} | {ns(m2c[0],4)}@c={ns(m2c[1],3)} | {ns(vend,5)} [{ns(-om-d.T,5)}] | {ns(U1,4)} | {ns(U2,4)} | {ns(U0p,3)} [{ns(pr,3)}] ({info0}, c={ns(cv0,2)}) | {ns(LB,3)} | {ns(worst[0],4)}@{ns(worst[1],3)} | {ok}")
print(f"# time {time.time()-t00:.1f}s")
