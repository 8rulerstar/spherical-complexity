# [numerical only] q-Taylor coefficients of Psi_c(q;e)-2Sigma_c(e) at e=E_t(c) (and optional extra e),
# and the leading spectral-truncation slope a (n_1(q)=1+|D|/k-a|q|+...), for c -> 1.
# Uses ../../second-moment/calc/pair.py, ../../annealed/calc/core.py, ../../odd-p-trunc/calc/trunc.py read-only.
import os,sys
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
import numpy as np
R=__import__('os').path.normpath(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)), '../..'))
for d in ('second-moment/calc','annealed/calc','odd-p-trunc/calc'): sys.path.insert(0,R+'/'+d)
import pair, core, trunc
from scipy.optimize import brentq
def taylor(e,c,p,h):
    S=pair.Sigma(e,c,p); f={0:0.0}; v=None
    for k in (1,2,3):
        P,v,_=pair.Psi(k*h,e,c,p,v0=v); f[k]=P-2*S
    v=None
    for k in (-1,-2,-3):
        P,v,_=pair.Psi(k*h,e,c,p,v0=v); f[k]=P-2*S
    d2=(-f[2]+16*f[1]-30*f[0]+16*f[-1]-f[-2])/(12*h*h)
    d3=(f[2]-2*f[1]+2*f[-1]-f[-2])/(2*h**3)
    d4=(-f[3]+12*f[2]-39*f[1]+56*f[0]-39*f[-1]+12*f[-2]-f[-3])/(6*h**4)
    return d2,d3,d4
def slope_a(e,c,p,qs=(0.002,0.004)):
    out=[]
    for q in qs:
        _,_,B,WW=trunc.mats(q,e,c,p); _,n,_=trunc.cost(B,WW)
        _,_,B0,W0=trunc.mats(0.0,e,c,p); _,n0,_=trunc.cost(B0,W0)
        out.append((min(n0)-min(n))/q)
    a1,a2=out; return 2*a1-a2, out   # Richardson (linear error in q)
def G_cubic(kap,k,a):
    # -max_{theta in[0,1]} [ -kap k a theta/2 - a^3 (1-theta)^3/6 ]
    th=np.linspace(0,1,20001); g=-kap*k*a*th/2-a**3*(1-th)**3/6; return -g.max()
if __name__=="__main__":
    p=int(sys.argv[1]); cs=[float(x) for x in sys.argv[2].split(',')]; de=[float(x) for x in sys.argv[3].split(',')] if len(sys.argv)>3 else [0.0]
    for c in cs:
        Et=brentq(lambda x: float(core.spectral(x,c,p)[2]),0.4,1.0,xtol=1e-13)
        for dd in de:
            e=Et-dd
            yb,Vy,D,_,_,_=core.spectral(e,c,p); kap=Vy*(yb+2-Vy)/(2-Vy)
            d2,d3,d4=taylor(e,c,p,0.01); d2b,d3b,d4b=taylor(e,c,p,0.02)
            line=f"p={p} c={c} E_t={Et:.10f} e=E_t-{dd} D={D:+.3e} kapD={kap*D:+.6e} Psi''={d2:+.6e} U=Psi'''/6={d3/6:+.6e} (h=.02:{d3b/6:+.6e}) U/(1-c)={d3/6/(1-c):+.5f} a4=Psi''''/24={d4/24:+.5f} (h=.02:{d4b/24:+.5f}) Vy={Vy:.6f} kap={kap:.6f}"
            if p%2==1 and dd==0.0:
                a,raw=slope_a(e,c,p); G=G_cubic(kap,Vy,a)
                line+=f" a={a:.6f} raw={raw[0]:.6f},{raw[1]:.6f} a^3/6={a**3/6:.6f} G={G:.6f} U/G={d3/6/G:+.5f}"
            print(line,flush=True)
