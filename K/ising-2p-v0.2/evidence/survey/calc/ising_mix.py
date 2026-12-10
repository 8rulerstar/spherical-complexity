# Annealed fixed-energy count of 1-flip-stable states (local maxima) for Ising 2+p mixture
# xi(q) = (c q^2 + (1-c) q^p)/2  (c=1: SK with e = x^T A x/(2n)), margin b=0.
# Derivation: REPORT.md section 3. Spectral test D = ybar + V_y - 2 (outlier of GOE A under the Palm tilt).
import os; os.environ["OPENBLAS_NUM_THREADS"]="1"
import numpy as np
from scipy.special import log_ndtr
from scipy.optimize import brentq, minimize_scalar
from scipy.stats import norm
def s_of(t): return np.exp(norm.logpdf(t)-log_ndtr(t))
def t_of(u): return brentq(lambda t: t+s_of(t)-u, -40, 40)   # t+s(t)=u
LOG2=np.log(2)
def pieces(c,p):
    x1=c/2+(1-c)/2; x1p=c+(1-c)*p/2; x1pp=c+(1-c)*p*(p-1)/2
    M=np.array([[x1,x1p],[x1p,x1p+x1pp]]); return x1p, np.linalg.inv(M)
def F(e,r,c,p):
    x1p,Mi=pieces(c,p); t=t_of(r/np.sqrt(x1p)); s=s_of(t); v=np.array([e,r])
    return LOG2+log_ndtr(t)+s*s/2-0.5*v@Mi@v
def opt(e,c,p):
    res=minimize_scalar(lambda r:-F(e,r,c,p),bounds=(1e-6,10),method='bounded',options={'xatol':1e-12})
    return res.x,-res.fun
def D(e,c,p):
    r,_=opt(e,c,p); x1p,_=pieces(c,p); t=t_of(r/np.sqrt(x1p)); s=s_of(t); Vg=1-s*(t+s)
    e2=(p*e-r)/(p-2); ybar=2*e2/np.sqrt(c); Vy=1-(c/x1p)*(1-Vg)
    return ybar+Vy-2
def sk():
    Sig=lambda e:(lambda t:LOG2+log_ndtr(t)+s_of(t)**2/2-e*e)(t_of(2*e))
    Dk=lambda e:(lambda t:2*e+1-s_of(t)*(t+s_of(t))-2)(t_of(2*e))
    ec=brentq(Dk,0.3,0.76); e0=brentq(Sig,0.6,1.2); return ec,Sig(ec),e0
PSK=0.7631667   # SK ground state (Parisi numerics, Num)
if __name__=="__main__":
    ec,Sc,e0=sk(); print(f"SK check: e_c={ec:.10f} Sigma(e_c)={Sc:.6f} annealed zero={e0:.6f}")
    for p in (3,4,6):
        print(f"p={p}:  c   e_t   Sigma_ann(e_t)  e0(ann zero)  sqrt(c)*P_SK  window(e_t<sqrt(c)P_SK)")
        for c in (0.99,0.95,0.9,0.8,0.7,0.6,0.5,0.4,0.3,0.2,0.1):
            try:
                et=brentq(lambda e:D(e,c,p),0.05,1.5,xtol=1e-10)
            except ValueError: print(f"   {c:.2f} no zero of D in [0.05,1.5]"); continue
            Se=opt(et,c,p)[1]; ez=brentq(lambda e:opt(e,c,p)[1],et if Se>0 else 0.05,2.0,xtol=1e-9) if Se>0 else float('nan')
            lb=np.sqrt(c)*PSK; print(f"   {c:.2f} {et:.6f} {Se:.6f} {ez:.6f} {lb:.6f} {'YES' if (et<lb and Se>0) else 'no'}")
