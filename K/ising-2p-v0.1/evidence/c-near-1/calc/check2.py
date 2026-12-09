# [numerical only] (1) rank of K_2(q), K_p(q) on |q|<1; (2) D'(E_t) and predicted E_t-e_sm = U^2/(2 kap |a4| D');
# (3) U/G at c=0.7,0.75 (p=3). Reads coefficients passed on the command line for (2).
import os,sys
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
import numpy as np
R=__import__('os').path.normpath(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)), '../..'))
for d in ('second-moment/calc','annealed/calc'): sys.path.insert(0,R+'/'+d)
import pair, core
from scipy.optimize import brentq
for p in (2,3,4,5,6):
    ev=[np.linalg.eigvalsh(pair.Kblock(q,p,1.0)) for q in np.linspace(-0.99,0.99,199)]
    ev=np.array(ev); print(f"K_{p}: min eig over q in[-.99,.99] = {ev[:,0].min():.3e}, 2nd = {ev[:,1].min():.3e}; at q=0: {np.round(ev[99],6)}")
for c,p,U,a4 in [(0.8,3,6.966757e-02,-0.30995),(0.9,3,2.457562e-02,-0.26750),(0.95,3,1.006962e-02,-0.24557),(0.99,3,1.688598e-03,-0.22737),(0.999,3,1.618885e-04,-0.22318)]:
    Et=brentq(lambda x: float(core.spectral(x,c,p)[2]),0.4,1.0,xtol=1e-13); h=1e-5
    Dp=(float(core.spectral(Et+h,c,p)[2])-float(core.spectral(Et-h,c,p)[2]))/(2*h)
    yb,Vy,_,_,_,_=core.spectral(Et,c,p); kap=Vy*(yb+2-Vy)/(2-Vy)
    print(f"c={c} p={p} D'(E_t)={Dp:.5f} kap={kap:.5f} predicted E_t-e_sm={U*U/(2*kap*abs(a4)*Dp):.4e}")
