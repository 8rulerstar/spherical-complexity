# Float check of the hand-derived Psi''(0) expression (PROOF.md sec.2) against kappa*D.  [numerical only]
import os,sys
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(HERE,'../../annealed/calc'))
import numpy as np, core
def hand(e,c,p,b=0.0):
    A=c+(1-c)*p/2; B=c+(1-c)*p*(p-1)/2; S0=np.sqrt(A)
    y2=float(core.opt_y2(e,c,p,b)[0]); yp=e-y2; R=2*y2+p*yp; u=(R-b)/S0
    _,l,mm=core.J_full(u); tau=float(l-(mm-u)); m=float(core.mills(tau))
    V=1-m*(tau+m); Jpp=(V-1)/V
    etaT=m/S0; etaE=2*(e-S0*m)
    gam=(A+B+2*c)*etaT+(A+c)*etaE
    beta=-Jpp*R/A+gam/(A+c)
    Fqq=-1+2*Jpp*R**2/A+c**2*m**2*u**2/A**2-2*gam**2/(A+c)+c*(2*etaT+etaE)**2
    return Fqq+2*beta**2/(1/(A+c)-Jpp/A), (2*etaT+etaE)*np.sqrt(c), 2*y2/np.sqrt(c)
for c,p,b in [(0.9,4,0),(0.9,3,0),(0.5,4,0),(0.3,6,0),(0.9,4,0.2),(0.7,5,0.1)]:
    for e in [0.3,0.45,0.6,0.7]:
        try:
            yb,Vy,D,Vg,l,m=[float(x) for x in core.spectral(e,c,p,b)]
        except Exception as ex: continue
        h,yb2,yb3=hand(e,c,p,b); k=Vy*(yb+2-Vy)/(2-Vy)
        print(c,p,b,e,f"hand={h:+.12f} kD={k*D:+.12f} diff={h-k*D:+.1e} ybar={yb:.6f} {yb2:.6f} {yb3:.6f}")
