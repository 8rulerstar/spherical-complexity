# Deterministic finite-N evaluation of the Lemma 1 representation (no Monte Carlo):
#   E X_N(I) = 2^N * int dr p_N(r) P(e in I | r) psi_N((r-b)/sqrt(a_N)),
#   psi_N(u) = P(min_i g_i - gbar >= -u) = N int phi(m) Phi(-m)^{N-1} P(Z_1+..+Z_{N-1} <= N u) dm,
#   Z_i iid density phi(z+m)/Phi(-m) on z>=0  (condition on the minimum m and its index).
# The (N-1)-fold convolution is computed on a midpoint lattice of step h by FFT with truncation at N u (exact for Z>=0).
import os
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
import numpy as np, math, sys
from scipy.signal import fftconvolve
from scipy.special import log_ndtr, logsumexp
from math import comb, factorial
def conv_trunc(a,b,L): return np.maximum(fftconvolve(a,b)[:L],0.0)
def log_cdf_sum(m,n,T,h):
    """log P(sum of n iid Z <= T), Z density phi(z+m)/Phi(-m) on [0,inf), midpoint lattice step h.
    Exponential tilt e^{kappa z} (saddle: tilted mean = T/n) keeps every partial convolution concentrated
    inside [0,T], so FFT round-off does not hit the relevant region; the tilt is undone exactly at the end."""
    nmax=int(math.floor((T-n*h/2)/h))   # sum of lattice indices allowed
    if nmax<0: return -np.inf
    L=nmax+1; z=(np.arange(L)+0.5)*h
    from scipy.optimize import brentq
    tgt=T/n
    tt=brentq(lambda x: x+math.exp(-0.5*x*x-0.5*math.log(2*math.pi)-log_ndtr(x))-tgt,-60,60) if tgt>0 else -60.0
    kappa=min(tt+m,0.0)                  # tilted law N(kappa-m,1) on z>=0 has mean tgt; no tilt if CDF is O(1)
    lf=-0.5*(z+m)**2-0.5*math.log(2*math.pi)-log_ndtr(-m)+math.log(h)+kappa*z
    sh=lf.max(); f=np.exp(lf-sh)
    res=None; lres=0.0; base=f.copy(); lb=0.0; k=n
    while k>0:
        if k&1:
            if res is None: res=base.copy(); lres=lb
            else:
                res=conv_trunc(res,base,L); sc=res.max()
                if sc<=0: return -np.inf
                res/=sc; lres+=lb+math.log(sc)
        k>>=1
        if k>0:
            base=conv_trunc(base,base,L); sc=base.max()
            if sc<=0: return -np.inf
            base/=sc; lb=2*lb+math.log(sc)
    # res(j) = tilted density of index-sum j (scaled); undo tilt: multiply by e^{-kappa*S}, S=(j+n/2)h
    S=(np.arange(L)+n/2)*h
    w=np.log(np.maximum(res,1e-320))-kappa*S
    return lres+n*sh+logsumexp(w)
def log_psi(N,u,h=0.01,mgrid=None):
    if u<=0: return -np.inf
    if mgrid is None: mgrid=np.linspace(-7,2,181)
    vals=np.array([ -0.5*m*m-0.5*math.log(2*math.pi)+(N-1)*log_ndtr(-m)+log_cdf_sum(m,N-1,N*u,h) for m in mgrid])
    dm=mgrid[1]-mgrid[0]
    return math.log(N)+logsumexp(vals)+math.log(dm)
def model(N,c,p):
    b2=c; bp=factorial(p)*(1-c)/2                 # beta^2
    aN=b2*comb(N-2,1)/N + bp*comb(N-2,p-1)/N**(p-1)
    v2=b2*comb(N,2)/N**2; vp=bp*comb(N,p)/N**p   # Var(H_k)/N
    C=np.array([[v2+vp,2*v2+p*vp],[2*v2+p*vp,4*v2+p*p*vp]])  # Cov(e,r)*N
    return aN,C
def log_EX(N,c,p,lo,hi,ugrid,logpsi_vals,b=0.0):
    from scipy.interpolate import CubicSpline
    fin=np.isfinite(logpsi_vals); cs=CubicSpline(ugrid[fin],logpsi_vals[fin])
    ugrid=np.linspace(ugrid[fin][0],ugrid[-1],6000); logpsi_vals=cs(ugrid)   # log psi is smooth in u
    aN,C=model(N,c,p)
    var_r=C[1,1]/N; rho=C[0,1]/C[1,1]; s2=(C[0,0]-C[0,1]**2/C[1,1])/N
    r=ugrid*math.sqrt(aN)+b
    from scipy.stats import norm
    lpr=norm.logpdf(r,scale=math.sqrt(var_r))
    sd=math.sqrt(max(s2,1e-300))
    pe=np.log(np.maximum(norm.cdf((hi-rho*r)/sd)-norm.cdf((lo-rho*r)/sd),1e-300))
    tot=lpr+pe+logpsi_vals
    du=ugrid[1]-ugrid[0]
    return N*math.log(2)+logsumexp(tot)+math.log(du*math.sqrt(aN))
if __name__=="__main__":
    mode=sys.argv[1]
    if mode=="psi":   # (1/N)log psi_N(u) vs J(u)
        from core import J
        for u in [0.5,1.0,1.5]:
            row=[f"u={u} J={float(J(u)):.6f}"]
            for N in [16,50,100,200,400]:
                row.append(f"N={N}:{log_psi(N,u,h=0.01)/N:.6f}")
            print(" ".join(row),flush=True)
        print("h-check N=100,u=1:",log_psi(100,1.0,h=0.02)/100,log_psi(100,1.0,h=0.01)/100,log_psi(100,1.0,h=0.005)/100)
    if mode=="small":  # compare with brute-force bins, N<=16, p=3
        c=float(sys.argv[2])
        for N in [8,10,12,14,16]:
            ug=np.linspace(0.005,4.0,400)
            lp=np.array([log_psi(N,u,h=0.004) for u in ug])
            out=[]
            for lo in np.arange(0.0,1.0,0.1):
                out.append(f"[{lo:.1f},{lo+0.1:.1f}):{math.exp(log_EX(N,c,3,lo,lo+0.1,ug,lp)):.5f}")
            print(f"c={c} N={N} exact E[#] per bin: "+" ".join(out),flush=True)
    if mode=="trend":  # (1/N) log E X_N((e-eta,e+eta)) vs Sigma(e)
        from core import Sigma
        c=float(sys.argv[2]); p=int(sys.argv[3]); eta=0.01
        es=[0.45,0.6,0.75]
        tg={e:max(float(Sigma(x,c,p)) for x in np.linspace(e-eta,e+eta,21)) for e in es}
        print(f"# c={c} p={p} eta={eta}; target sup_(|e'-e|<eta) Sigma(e'): "+" ".join(f"e={e}:{tg[e]:.6f}" for e in es), flush=True)
        for N in [25,50,100,200,400]:
            ug=np.linspace(0.05,3.5,70)
            lp=np.array([log_psi(N,u,h=0.02 if N>=200 else 0.01, mgrid=np.linspace(-7,2,121)) for u in ug])
            print(f"N={N} "+" ".join(f"e={e}:{log_EX(N,c,p,e-eta,e+eta,ug,lp)/N:.6f}" for e in es), flush=True)
