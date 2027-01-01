# Is the small-b "failure U1-T>0" a failure of (C3) itself (which only asks for SOME k1<p<k2) or of the choice k1=p-0.2eps?
# usage: n5_k1choice.py a rho b n_target
import sys
from core import *
from c3 import *
a = int(sys.argv[1]); rho = mpf(sys.argv[2]); b = int(sys.argv[3]); nt = mpf(sys.argv[4])
mp.mp.dps = 50
M = Model(a, rho, b); u_ = ua(a); ta = mp.sqrt(u_/(1-rho)); g = ta*mp.sqrt(rho/b)
# near branch point with n = nt : scan eps downward from n=1
e1 = find_p(M, lambda e: data(M, 1-e).n - 1, g/3, 3*g, 80)
elo = e1
while data(M, 1-elo).n > nt: elo *= mpf('0.99')
eps = find_p(M, lambda e: data(M, 1-e).n - nt, elo, elo/mpf('0.99'), 100); p = 1-eps
set_dps_for(b, p, 60); d = data(M, p)
ns = mp.nstr
print(f"## a={a} rho={rho} b={b}: n={ns(d.n,5)} eps={ns(eps,8)} R={ns(d.R,5)} T={ns(d.T,5)} t2v={ns(d.t2v,5)} b0={ns(d.b0,4)} eps*sigma_tau={ns(eps*sigma_tau(M,d),4)}")
print("kappa   U1(k=p-kappa eps)-T  active  cert | U0(-kappa)-T  U0(+kappa)-T | U2(k=p+kappa eps)-T")
for kap in ['0.001','0.005','0.01','0.02','0.05','0.1','0.15','0.2','0.25','0.3']:
    k = mpf(kap)
    s1 = Pair(M, d, p-k*eps); r1 = s1.sup_box(-1); H = -s1.Qm.copy(); H[0,0] += 1/(2*d.B); cert = max(mp.eigsy(H, eigvals_only=True))
    s2 = Pair(M, d, p+k*eps); r2 = s2.sup_box(+1)
    um = U0_at(M, d, p-k*eps); up = U0_at(M, d, p+k*eps)
    print(f"{kap:6s} {ns(r1[0]-d.T,5):>12s} {r1[2]} {ns(cert,2):>9s} | {ns(um[0]-d.T,5):>12s} {ns(up[0]-d.T,5):>12s} ({um[3]},{up[3]}) | {ns(r2[0]-d.T,5):>12s} {r2[2]}")
# U0 on a fine grid of [-0.02, 0.2]
worst = max((U0_at(M, d, p+mpf(i)/500*eps)[0]-d.T, mpf(i)/500) for i in range(-10, 101) if i != 0)
print(f"max of U0-T over kappa in [-0.02,0.2] (grid 1/500, kappa!=0): {ns(worst[0],4)} at kappa={ns(worst[1],3)}")
# C1, C2 at this point
base = L2base(M, d)
cs = [sg*mpf(i)/200 for i in range(1, 200) for sg in (1,-1)] + [1-mp.exp(mp.log(mpf(10)**-5)+(mp.log(mpf(30))-mp.log(mpf(10)**-5))*i/60)/max(d.R, 31) for i in range(61)]
l2 = max((L2(M, d, p+eps*c, base), c) for c in cs)
l1 = max((L1(M, d, sg*r*p), sg*r) for r in [mpf(i)/200 for i in range(1, 200)] + [1-mpf(10)**-j for j in (3,4,5,6,7,8)] for sg in (1,-1))
print(f"max L2 = {ns(l2[0],4)} at c={ns(l2[1],4)};  max L1 = {ns(l1[0],4)} at q/p={ns(l1[1],6)}")
