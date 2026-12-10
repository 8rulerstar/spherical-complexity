# [numerical only] q^4 Taylor coefficient a4(c,p) of Psi_c(q;e,e)-2Sigma_c(e) at e=E_t(c), 2+p mixture, even p.
# Purpose: locate c_A(p) where a4(c,E_t(c)) changes sign. If a4>0 at E_t, the pair condition fails just below E_t
# (local necessary condition), so c_0(p) >= c_A(p). Reads ../../second-moment/calc/pair.py, ../../annealed/calc/core.py (read-only).
# Usage: OMP_NUM_THREADS=1 python3 -B a4_scan.py scan p c1,c2,...   |   a4_scan.py bis p clo chi tol
import os,sys
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
R=__import__('os').path.normpath(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)), '../..'))
for d in ('second-moment/calc','annealed/calc'): sys.path.insert(0,R+'/'+d)
import pair, core
from scipy.optimize import brentq
def Et(c,p):
    f=lambda x: float(core.spectral(x,c,p)[2])
    return brentq(f,0.3,1.0,xtol=1e-13)
def a4(c,p,h):
    e=Et(c,p); S=pair.Sigma(e,c,p); f={0:0.0}; v=None
    for k in (1,2,3):
        P,v,_=pair.Psi(k*h,e,c,p,v0=v); f[k]=P-2*S
    # even p: Psi even in q, use symmetric values
    d4=(-2*f[3]+24*f[2]-78*f[1]+56*f[0])/(6*h**4)
    d2=(-2*f[2]+32*f[1]-30*f[0])/(12*h*h)
    return e,d2,d4/24
def line(c,p):
    e,d2,A1=a4(c,p,0.01); _,_,A2=a4(c,p,0.02)
    yb,Vy,D,_,_,_=core.spectral(e,c,p)
    return f"p={p} c={c:.6f} E_t={e:.10f} D={D:+.1e} Psi''={d2:+.2e} a4(h=.01)={A1:+.6f} a4(h=.02)={A2:+.6f} Sigma={pair.Sigma(e,c,p):.6f}", A1
if __name__=="__main__":
    mode=sys.argv[1]; p=int(sys.argv[2])
    if mode=="scan":
        for c in [float(x) for x in sys.argv[3].split(',')]:
            print(line(c,p)[0],flush=True)
    else:
        lo,hi,tol=float(sys.argv[3]),float(sys.argv[4]),float(sys.argv[5])
        slo=line(lo,p)[1]; shi=line(hi,p)[1]; print("bracket",lo,slo,hi,shi,flush=True)
        assert slo>0>shi
        while hi-lo>tol:
            m=(lo+hi)/2; s=line(m,p); print(s[0],flush=True)
            if s[1]>0: lo=m
            else: hi=m
        print(f"c_A(p={p}) in [{lo:.5f},{hi:.5f}]",flush=True)
