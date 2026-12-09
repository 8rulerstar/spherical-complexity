# [numerical only] (1) SK pair exponent R_0(q,e) (SK eq:pair, b=0) vs mixed-model Psi_c(q;e) for c->1.
# (2) closed form at c=1: a(1,e) = |2e/(2-V) + (2-2e)(V-1)/V| (= V at D=0) vs trunc slope at c near 1.
# (3) q^4 coefficient of R_0 at e_c by finite differences.
import os,sys
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
import numpy as np
R=__import__('os').path.normpath(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)), '../..'))
for d in ('second-moment/calc','annealed/calc','odd-p-trunc/calc','c-near-1/calc'): sys.path.insert(0,R+'/'+d)
import pair, core
from scipy.optimize import minimize_scalar, brentq
from scipy.stats import norm
def h(cc,rho):
    w=(1+rho)/2
    f=lambda z: -(-z*z/2+w*np.log(max(float(pair.Phi2(cc+z,cc+z,rho)),1e-300)))
    r=minimize_scalar(f,bounds=(-8,8),method="bounded",options={"xatol":1e-11}); return -r.fun
def S0(q,tau):
    w=(1+q)/2; H=-w*np.log(w)-(1-w)*np.log(1-w)
    return np.log(2)+H+2*tau*tau*(1+q*q)+sum(h(2*tau*(1+rho),rho) for rho in (q,-q))
def R0(q,e):
    r=minimize_scalar(lambda tau: S0(q,tau)-4*tau*e,bounds=(-2,3),method="bounded",options={"xatol":1e-11}); return r.fun
def sk_pars(e):
    t=brentq(lambda t: t+norm.pdf(t)/norm.cdf(t)-2*e,-5,5,xtol=1e-14); s=norm.pdf(t)/norm.cdf(t)
    V=1-s*(t+s); G=np.log(2*norm.cdf(t))+s*s/2; return t,s,V,G-e*e,2*e+V-2
ec=0.6721329760
if __name__=="__main__":
    mode=sys.argv[1]
    if mode=="ident":
        for e in (ec,ec-0.2):
            t,s,V,Sig,D=sk_pars(e)
            print(f"e={e:.6f} SK: t={t:.6f} V={V:.6f} Sigma={Sig:.8f} D={D:+.2e}; R0(0)-2Sigma={R0(0.0,e)-2*Sig:+.2e}",flush=True)
            for q in (0.1,0.3,0.6):
                r=R0(q,e)-2*Sig; line=f"  q={q} R0-2Sig={r:+.8f}"
                for c in (0.999,0.9999):
                    P,_,_=pair.Psi(q,e,c,3); Sc=pair.Sigma(e,c,3); line+=f" | c={c} p=3 Psi-2Sig={P-2*Sc:+.8f}"
                    P,_,_=pair.Psi(q,e,c,4); Sc=pair.Sigma(e,c,4); line+=f" p=4 {P-2*Sc:+.8f}"
                print(line,flush=True)
        t,s,V,Sig,D=sk_pars(ec)
        for hh in (0.02,0.04):
            f=[R0(k*hh,ec)-2*Sig for k in (0,1,2,3)]   # R0 even in q
            d4=(-f[3]+12*f[2]-39*f[1]+56*f[0]-39*f[1]+12*f[2]-f[3])/(6*hh**4)
            print(f"R0 at e_c: q^4 coeff by FD h={hh}: {d4/24:+.5f}; R0(q)-2Sig at q=.15: {R0(0.15,ec)-2*Sig:+.3e} (q^4*-.0286={-.0286*.15**4:+.3e})",flush=True)
    if mode=="slope":
        import trunc
        from coef import slope_a
        for c in (0.999,0.9999):
            Et=brentq(lambda x: float(core.spectral(x,c,3)[2]),0.4,1.0,xtol=1e-13)
            for dd in (0.0,0.05,0.2):
                e=Et-dd; yb,Vy,Dc,_,_,_=core.spectral(e,c,3)
                a,_=slope_a(e,c,3)
                t,s,V,Sig,D=sk_pars(e); af=abs(2*e/(2-V)+(2-2*e)*(V-1)/V)
                print(f"c={c} e=E_t-{dd}={e:.6f} code a={a:.6f} Vy={Vy:.6f} | c=1 formula a={af:.6f} V={V:.6f} D1={D:+.3e}",flush=True)
