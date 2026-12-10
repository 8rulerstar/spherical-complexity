# [numerical only] Map of the pair condition d(q;e) = Psi(q;e) - 2 Sigma(e) < 0 (0<|q|<1) over c, for e in [e_1(c), E_t(c)).
# e_1(c): lower root of Sigma = 0.01.  Uses ../../../second-moment/calc/pair.py and ../../../annealed/calc/core.py read-only.
# smallq = max d over 0<|q|<QMIN; values below ~1e-7 are at the solver/Sigma noise level (d0 = d(q=0), should be 0).
# usage:
#   scan_c0.py grid  p  c1,c2,...  n_e  [dq=0.002]   -> per-e lines + per-c summary
#   scan_c0.py cbis  p  c_lo c_hi  [eps=1e-6] [dq=0.002]  -> bisection in c of M(c) = max_{|q|>=0.02} d(q; E_t(c)-eps)
import os,sys,time
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
import numpy as np
R=__import__('os').path.normpath(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)), '../../..'))
for d in ('second-moment/calc','annealed/calc'): sys.path.insert(0,R+'/'+d)
import pair, core
from scipy.optimize import brentq, minimize_scalar
QMAX=0.998; QMIN=0.02   # |q|<QMIN is the origin region (reported separately as smallq)
def Hb(x): return -x*np.log(x)-(1-x)*np.log(1-x)
def ends(c,p):
    S=lambda e: float(core.Sigma(e,c,p)); D=lambda e: float(core.spectral(e,c,p)[2])
    Et=brentq(D,0.4,1.0,xtol=1e-13)
    lo=1e-4
    e1=brentq(lambda e:S(e)-0.01,lo,0.45,xtol=1e-12) if S(lo)<0.01 else lo
    return e1,Et,S
def profile(e,c,p,dq):
    qs,d,res,S=pair.scan_q(e,c,p,dq=dq,qmax=QMAX)
    if p%2==0: pass
    far=np.abs(qs)>=QMIN-1e-12; small=(np.abs(qs)>1e-12)&~far
    j=int(np.argmax(np.where(far,d,-np.inf)))
    i0=int(np.argmin(np.abs(qs)))
    return qs,d,res,S,j,float(np.max(d[small])),float(d[i0])
def refine(e,c,p,q0,dq,S):
    a,b=q0-dq,q0+dq
    r=minimize_scalar(lambda q:-(pair.Psi(q,e,c,p)[0]-2*S),bounds=(a,b),method='bounded',options={'xatol':1e-7})
    return -r.fun,r.x
def locmax(qs,d):
    return [(round(float(qs[j]),3),float('%.3e'%d[j])) for j in range(1,len(qs)-1)
            if d[j]>=d[j-1] and d[j]>=d[j+1] and abs(qs[j])>=QMIN]
def grid(p,cs,n_e,dq):
    print(f"# grid p={p} dq={dq} qmax={QMAX} qmin(far)={QMIN}; cols: e Sigma D far_max argq smallq_max locmax resid cover",flush=True)
    summ=[]
    for c in cs:
        e1,Et,S=ends(c,p)
        es=list(np.linspace(e1,Et-2e-3,n_e))+[Et-1e-3,Et-3e-4,Et-1e-4,Et-1e-5,Et-1e-6]
        print(f"# c={c} p={p} e_1={e1:.8f} E_t={Et:.10f} Sigma(E_t)={S(Et):.6f}",flush=True)
        worst=(-np.inf,None,None); first=None; t0=time.time()
        for e in es:
            qs,d,res,Se,j,sm,d0=profile(e,c,p,dq)
            fm,fq=d[j],qs[j]
            if fm>-1e-6:   # near zero or positive: refine
                fm2,fq2=refine(e,c,p,fq,dq,Se); fm,fq=max(fm,fm2),(fq2 if fm2>fm else fq)
            D=float(core.spectral(e,c,p)[2]); cov=Hb((1-QMAX)/2)<Se
            print(f"{e:.8f} {Se:.6f} {D:+.4e} {fm:+.4e} {fq:+.4f} {sm:+.2e} d0={d0:+.1e} {locmax(qs,d)[:3]} {res.max():.0e} {cov}",flush=True)
            if fm>worst[0]: worst=(fm,e,fq)
            if (fm>0 or sm>1e-7) and first is None: first=(e,fq,fm,sm)
        summ.append((c,e1,Et,worst,first))
        print(f"## c={c} p={p} worst_far={worst[0]:+.4e} at e={worst[1]:.8f} (E_t-{Et-worst[1]:.1e}) q={worst[2]:+.4f}; first_violation={first} ({time.time()-t0:.0f}s)",flush=True)
    print("# SUMMARY p=%d"%p)
    for c,e1,Et,w,f in summ:
        print(f"# c={c} e_1={e1:.6f} E_t={Et:.8f} worst_far={w[0]:+.3e} q={w[2]:+.3f} e=E_t-{Et-w[1]:.1e} violation={'none' if f is None else 'e=%.6f q=%+.3f'%(f[0],f[1])}")
def Mc(c,p,eps,dq):
    _,Et,S=ends(c,p); e=Et-eps
    qs,d,res,Se,j,sm,d0=profile(e,c,p,dq)
    fm,fq=refine(e,c,p,qs[j],dq,Se)
    return max(fm,d[j]),fq,sm,Et
def cbis(p,lo,hi,eps,dq):
    print(f"# cbis p={p} c in [{lo},{hi}] e=E_t(c)-{eps} dq={dq}",flush=True)
    for c in (lo,hi):
        m,q,sm,Et=Mc(c,p,eps,dq); print(f"{c:.6f} E_t={Et:.8f} M={m:+.3e} q={q:+.4f} smallq={sm:+.1e}",flush=True)
    for it in range(14):
        mid=(lo+hi)/2; m,q,sm,Et=Mc(mid,p,eps,dq); print(f"{mid:.6f} E_t={Et:.8f} M={m:+.3e} q={q:+.4f} smallq={sm:+.1e}",flush=True)
        if m>0: lo=mid
        else: hi=mid
    print(f"# c_0 (crossing of M at E_t-{eps}) in [{lo:.6f},{hi:.6f}]")
if __name__=="__main__":
    mode=sys.argv[1]; p=int(sys.argv[2])
    if mode=="grid":
        grid(p,[float(x) for x in sys.argv[3].split(',')],int(sys.argv[4]),float(sys.argv[5]) if len(sys.argv)>5 else 0.002)
    elif mode=="cbis":
        cbis(p,float(sys.argv[3]),float(sys.argv[4]),float(sys.argv[5]) if len(sys.argv)>5 else 1e-6,float(sys.argv[6]) if len(sys.argv)>6 else 0.002)
