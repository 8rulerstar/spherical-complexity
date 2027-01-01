# The end point n = 1 of the near branch: data only (no (C1)-(C3)).  usage: d2_endpoint.py
# R_1 = b*eps at n=1, T(n=1) (nonemptiness of {T>0, n<1}), comparison with the expansions of lem:expansion,
# eps*sigma_tau, t^2 v, b0, Sigma(E,y)-T, monotonicity eps*T_eps and t_a*E_eps at n=1 (lem:interval).
# Uses m4_num/core.py (another reviewer's implementation) for the data of [E].
import sys, time
import os as _os;_ROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))+'/'
sys.path.insert(0, _ROOT+'m4_num')
from core import *
t0 = time.time(); ns = lambda x, k=5: mp.nstr(x, k)
print("a rho b | R_1 | R_1/(t_a sqrt(rho b)) | T(n=1) | R_0(1)=e^{2+w/2} | (T-Tinf)R [->1+w] | eps*sig_tau [-rho t_a] | t2v [w] | eps*T_eps [1/2] | t_a*E_eps [-1/2] | Sigma(E,y)-T - (log(1/eps)/2+c_S)")
for a, rho in [(3,'0.5'),(4,'0.6'),(5,'0.2'),(8,'0.8'),(3,'0.05'),(20,'0.95')]:
    rho = mpf(rho)
    for b in [160, 640, 2560, 40960, 10**6, 10**8]:
        mp.mp.dps = 40; M = Model(a, rho, b); u_ = ua(a); w = (a-1)*u_; ta = mp.sqrt(u_/(1-rho)); g = ta*mp.sqrt(rho/b)
        try: eps = find_p(M, lambda e: data(M, 1-e).n - 1, g/4, 4*g, 120)
        except Exception as ex: print(a, rho, b, 'no root', ex); continue
        mp.mp.dps = 60; M = Model(a, rho, b); eps = mp.findroot(lambda e: data(M, 1-e).n - 1, (eps*(1-mpf(10)**-20), eps*(1+mpf(10)**-20)), solver="secant", tol=mpf(10)**-100, maxsteps=10, verify=False)
        d = data(M, 1-eps)
        if abs(d.n-1) > 1e-30: print(a, ns(rho,3), b, '| n=1 not bracketed on the near branch (n=%s)' % ns(d.n,6)); continue
        R = d.R; Tinf = mp.log(R)/2 - 1 - w/4
        st = sigma_tau(M, d)
        hh = eps*mpf(10)**-12; dp = data(M, 1-eps-hh); dm = data(M, 1-eps+hh)
        Te = (dp.T-dm.T)/(2*hh); Ee = (dp.E-dm.E)/(2*hh)
        ca = (1-rho)/a; ha = (1+w)/(a*ta); cS = mp.log(rho)/2 + w/4 - ha**2/(2*ca)
        X1 = M.x0(1); B = d.B; DS = X1*(1+B)-1
        Q2 = ((1+B)*d.E**2 - 2*d.E*d.y + X1*d.y**2)/DS
        Sig = mpf(1)/2 + Theta(B, d.y) - Q2/2
        print(f"{a} {ns(rho,3)} {b} | {ns(R,5)} | {ns(R/(ta*mp.sqrt(rho*b)),5)} | {ns(d.T,5)} | {ns(mp.exp(2+w/2),4)} | {ns((d.T-Tinf)*R,4)} [{ns(1+w,4)}] | {ns(eps*st,5)} [{ns(-rho*ta,5)}] | {ns(d.t2v,5)} [{ns(w,5)}] | {ns(eps*Te,4)} | {ns(ta*Ee,4)} | {ns(Sig-d.T-(mp.log(1/eps)/2+cS),3)}")
print(f"# time {time.time()-t0:.1f}s")
