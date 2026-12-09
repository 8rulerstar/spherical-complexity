# PROOF-v2 2.1 check: spectral Sigma (Mix.ann, sup over hb of Q-K0) vs annealed Theorem A formula
# Sigma_A(e)=log2+sup_r{J(r/sqrt(xi'))-(1/2)(e,r)M^{-1}(e,r)}, M=[[1/2,xi'],[xi',xi'+xi'']] (annealed/PROOF.md:56-57,101-102).
# Also checks K0(hb,r) = (hb-rc*r)^2/(2 tau2) + r^2/(2 xi') - J(r/sqrt(xi')). Floating point only [Num].
import os
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"): os.environ[k]="1"
import numpy as np
from scipy.special import log_ndtr
from scipy.optimize import minimize_scalar
from mixspec import Mix, s_of, t_of, LOG2
def J(u):
    t=t_of(u); return log_ndtr(t)+s_of(t)**2/2
for c,p,e in [(0.9,3,0.7),(0.8,4,0.7),(0.6,6,0.73),(0.8,6,0.6)]:
    m=Mix(c,p); x1,x2=m.x1,m.x2
    M=np.array([[0.5,x1],[x1,x1+x2]]); Mi=np.linalg.inv(M)
    g=lambda r: -(J(r/np.sqrt(x1))-0.5*np.array([e,r])@Mi@np.array([e,r]))
    res=minimize_scalar(g,bounds=(1e-6,10),method='bounded',options={'xatol':1e-12})
    SA=LOG2-res.fun
    SS,hb=m.ann(e)
    r=m.r_of(e,hb); k0=m.K0(hb,r)[0]
    k0c=(hb-m.rc*r)**2/(2*m.tau2)+r*r/(2*x1)-J(r/np.sqrt(x1))
    print(f"c={c} p={p} e={e} Sigma_spec={SS:.12f} Sigma_A={SA:.12f} diff={SS-SA:.1e} r_spec={r:.8f} r_A={res.x:.8f} K0_bfgs-K0_closed={k0-k0c:.1e}")
