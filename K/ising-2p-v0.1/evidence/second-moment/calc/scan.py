# Numerical scan of d(q;e) = Psi(q;e) - 2 Sigma(e) over q in [-qmax,qmax], e in [e_lo, e_hi].  [numerical only]
# usage: python scan.py c p e_lo e_hi n_e dq qmax  -> stdout log
import sys, time, numpy as np, pair
sys.path.insert(0,'../../annealed/calc'); import core
from scipy.optimize import brentq
c=float(sys.argv[1]); p=int(sys.argv[2])
def Hb(d): return -d*np.log(d)-(1-d)*np.log(1-d)
# lower zero of Sigma and E_t
S=lambda e: float(core.Sigma(e,c,p))
D=lambda e: float(core.spectral(e,c,p)[2])
e_minus=brentq(S,0.05,0.5,xtol=1e-12) if S(0.05)<0 else float('nan')
Et=brentq(D,0.4,1.0,xtol=1e-12)
e_lo=float(sys.argv[3]) if sys.argv[3]!='auto' else e_minus+1e-3
e_hi=float(sys.argv[4]) if sys.argv[4]!='auto' else Et
n_e=int(sys.argv[5]); dq=float(sys.argv[6]); qmax=float(sys.argv[7])
print(f"# c={c} p={p} e_minus={e_minus:.10f} E_t={Et:.10f} Sigma(E_t)={S(Et):.8f}")
print("# e Sigma D maxdev_offzero(q>=0.05) argq  second_local_max(q,val) worst_resid  endpoint_cover: H((1-qmax)/2)<Sigma")
for e in np.linspace(e_lo,e_hi,n_e):
    t=time.time()
    qs,d,res,Se=pair.scan_q(e,c,p,dq=dq,qmax=qmax)
    mask=np.abs(qs)>=0.05-1e-12
    i=np.argmax(np.where(mask,d,-np.inf))
    # interior local maxima of d other than q=0
    lm=[(qs[j],d[j]) for j in range(1,len(qs)-1) if d[j]>=d[j-1] and d[j]>=d[j+1] and abs(qs[j])>1e-9]
    lm=sorted(lm,key=lambda x:-x[1])[:2]
    # small-q check: d<0 for 0<|q|<0.05
    small=np.max(np.where((np.abs(qs)>0)&(~mask),d,-np.inf))
    cover=Hb((1-qmax)/2)<Se
    print(f"{e:.6f} {Se:.8f} {D(e):+.6f} {d[i]:+.6e} {qs[i]:+.3f} smallq_max={small:+.3e} locmax={[(round(a,3),float('%.3e'%b)) for a,b in lm]} resid={res.max():.1e} cover={cover} ({time.time()-t:.0f}s)",flush=True)
