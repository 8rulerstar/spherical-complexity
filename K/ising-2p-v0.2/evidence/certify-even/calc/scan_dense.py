# Dense numerical scan of d(q;e)=Psi(q;e)-2Sigma(e) for (c,p)=(0.9,4), q in (0,qmax], e in [e_-+de, E_t].  [numerical only]
# Uses ../../second-moment/calc/pair.py (read-only).  p even => Psi even in q; a few e also scanned at q<0 as a check.
# usage: python scan_dense.py n_e dq qmax  > ../logs/scan_dense.log
import os,sys,time
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
HERE=os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0,os.path.join(HERE,'../../second-moment/calc')); sys.path.insert(0,os.path.join(HERE,'../../annealed/calc'))
import numpy as np, pair, core
from scipy.optimize import brentq
c,p=0.9,4
n_e=int(sys.argv[1]); dq=float(sys.argv[2]); qmax=float(sys.argv[3])
S=lambda e: float(core.Sigma(e,c,p)); D=lambda e: float(core.spectral(e,c,p)[2])
em=brentq(S,0.05,0.5,xtol=1e-13); Et=brentq(D,0.4,1.0,xtol=1e-13)
print(f"# c={c} p={p} e_minus={em:.12f} E_t={Et:.12f}",flush=True)
print("# e Sigma D | max_{q>=0.05} d, argq | max_{0<q<0.05} d / q^2 | interior local maxima (q,d) | min margin ratio (2Sig-Psi)/Sig over q | resid",flush=True)
# e grid: uniform in [em+5e-4, Et-0.02] plus dense in [Et-0.02, Et]
es=list(np.linspace(em+5e-4,Et-0.02,n_e))+list(np.linspace(Et-0.02,Et,n_e//2+1))[1:]
neg_check=set(es[::max(1,len(es)//6)])
for e in es:
    t0=time.time(); Se=S(e)
    P0,v0,_=pair.Psi(0.0,e,c,p)
    sides=[1,-1] if e in neg_check else [1]
    for sg in sides:
        v=v0.copy(); q=0.0; qs=[];ds=[];rs=[]
        while True:
            q=round(q+sg*dq,10)
            if abs(q)>qmax+1e-12: break
            P,v,n=pair.Psi(q,e,c,p,v0=v); qs.append(q); ds.append(P-2*Se); rs.append(n)
        qs=np.array(qs); ds=np.array(ds); a=np.abs(qs)
        m1=a>=0.05-1e-12; i=np.argmax(np.where(m1,ds,-np.inf))
        sm=np.max(np.where(~m1,ds/qs**2,-np.inf))
        lm=[(round(qs[j],4),float('%.3e'%ds[j])) for j in range(1,len(qs)-1) if ds[j]>=ds[j-1] and ds[j]>=ds[j+1]]
        ratio=np.min(-ds/Se)
        print(f"{e:.9f} {Se:.8f} {D(e):+.6e} side={sg:+d} | {ds[i]:+.6e} {qs[i]:+.4f} | {sm:+.5e} | {lm[:3]} | {ratio:.4e} | {max(rs):.1e} ({time.time()-t0:.0f}s)",flush=True)
