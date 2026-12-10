# Spectral upper bound U(e) for Ising 2+p mixture (see PROOF.md).
# Reference law rho = N(0,C) for a site pair (g=h_i GOE row sum, y = sqrt(c) h_i + z_i flip field/2).
# Sigma(e) = log2 + sup_hb [Qp(hb,r) - K0(hb,r)],  U(e) = log2 + sup_hb [Qp - inf_v (K(hb,r,v)+phi)],
# r = p e - sqrt(c) hb (p-2)/2.  All numbers are floating point [Num].
import os
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"): os.environ[k]="1"
import numpy as np
from scipy.special import log_ndtr
from scipy.optimize import minimize, minimize_scalar, brentq
from scipy.stats import norm
LOG2=np.log(2.0)
def s_of(t): return np.exp(norm.logpdf(t)-log_ndtr(t))
def t_of(u): return brentq(lambda t: t+s_of(t)-u,-40,40)
def fcost(u): u=min(1.0,max(0.0,u)); return 0.5*(np.log1p(u)-u+u*u/2)
class Mix:
    def __init__(s,c,p):
        s.c,s.p=c,p; s.x1=c+(1-c)*p/2; s.x2=c+(1-c)*p*(p-1)/2
        sc=np.sqrt(c); s.C=np.array([[1,sc],[sc,s.x1]]); s.B=np.array([[1,sc],[sc,s.x2]])
        s.Qm=np.linalg.inv(s.C)-np.linalg.inv(s.C+s.B)
        s.rc=sc/s.x1; s.tau2=1-c/s.x1
    def r_of(s,e,hb): return s.p*e-np.sqrt(s.c)*hb*(s.p-2)/2
    def Qp(s,hb,r): w=np.array([hb,r]); return 0.5*w@s.Qm@w
    def Lam(s,a,l,g):
        D=1-2*g*s.tau2; A2=g*s.rc**2/D; A1=l+a*s.rc/D; P=1/s.x1-2*A2
        return -0.5*np.log(D)+a*a*s.tau2/(2*D)-0.5*np.log(s.x1*P)+A1*A1/(2*P)+log_ndtr(A1/np.sqrt(P))
    def K0(s,hb,r,x0=None):
        obj=lambda q:-(q[0]*hb+q[1]*r-s.Lam(q[0],q[1],0.0))
        res=minimize(obj,np.zeros(2) if x0 is None else x0,method='BFGS',options={'gtol':1e-11})
        return -res.fun,res.x
    def K(s,hb,r,v,x0=None):
        def obj(q):
            g=0.5-np.exp(q[2]); return -(q[0]*hb+q[1]*r+g*(hb*hb+v)-s.Lam(q[0],q[1],g))
        res=minimize(obj,np.array([0,0,np.log(0.5)]) if x0 is None else x0,method='BFGS',options={'gtol':1e-10})
        return -res.fun,res.x
    def Vy(s,hb,r):
        # variance of g under the gamma=0 optimal tilt: 1-(c/x1)(1-Vg), y ~ truncated normal with mean r
        t=t_of(r/np.sqrt(s.x1)); Vg=1-s_of(t)*(t+s_of(t)); return 1-(s.c/s.x1)*(1-Vg)
    def ann(s,e):
        f=lambda hb: s.Qp(hb,s.r_of(e,hb))-s.K0(hb,s.r_of(e,hb))[0]
        res=minimize_scalar(lambda hb:-f(hb),bounds=(-1,3),method='bounded',options={'xatol':1e-10})
        return LOG2-res.fun,res.x
    def D(s,e):
        S,hb=s.ann(e); r=s.r_of(e,hb); return hb+s.Vy(hb,r)-2,hb,r,S
    def inner(s,hb,r):
        k=2-hb; V=s.Vy(hb,r)
        if k<=0: return np.inf
        g=lambda v: s.K(hb,r,v)[0]+fcost(v/k-1)
        lo=min(k,V); hi=max(k,V)
        if V<=k: return s.K0(hb,r)[0]
        res=minimize_scalar(g,bounds=(lo,hi),method='bounded',options={'xatol':1e-11})
        # v>=2k branch costs at least f(1)+K0
        return min(res.fun, s.K0(hb,r)[0]+fcost(1.0)) if hi>2*k else res.fun
    def U(s,e,hb0):
        f=lambda hb: s.Qp(hb,s.r_of(e,hb))-s.inner(hb,s.r_of(e,hb))
        res=minimize_scalar(lambda hb:-f(hb),bounds=(hb0-0.3,min(hb0+0.3,1.999)),method='bounded',options={'xatol':1e-9})
        return LOG2-res.fun,res.x
# survey formula (REPORT.md (a)), for cross-check
def survey_Sigma(e,c,p):
    x1=c/2+(1-c)/2; x1p=c+(1-c)*p/2; x1pp=c+(1-c)*p*(p-1)/2
    Mi=np.linalg.inv(np.array([[x1,x1p],[x1p,x1p+x1pp]]))
    def F(r):
        t=t_of(r/np.sqrt(x1p)); s=s_of(t); v=np.array([e,r]); return LOG2+log_ndtr(t)+s*s/2-0.5*v@Mi@v
    res=minimize_scalar(lambda r:-F(r),bounds=(1e-6,10),method='bounded',options={'xatol':1e-12}); return -res.fun,res.x
