# U(e) vs Sigma(e) at a few energies; compare Sigma-U with cubic prediction coef*(e-e_t)^3. [Num]
import sys,time; sys.path.insert(0,'.')
from mixspec import *
c,p=float(sys.argv[1]),int(sys.argv[2])
m=Mix(c,p); Df=lambda e:m.D(e)[0]
et=brentq(Df,0.55,0.9,xtol=1e-11); h=1e-4; dD=(Df(et+h)-Df(et-h))/(2*h); k=2-m.D(et)[1]; coef=dD**3/(6*k**3)
print('c=%g p=%d e_t=%.8f coef=%.6f'%(c,p,et,coef),flush=True)
for de in [float(x) for x in sys.argv[3:]]:
    e=et+de; t0=time.time(); D,hb,r,S=m.D(e); Uv,hbU=m.U(e,hb)
    kk=2-hb; pred=D**3/(6*kk**3)
    print('e=%.6f D=%.6e Sigma=%.9f U=%.9f Sigma-U=%.4e  D^3/(6k^3)=%.4e  coef*de^3=%.4e hb*=%.5f hbU=%.5f (%.1fs)'%(e,D,S,Uv,S-Uv,pred,coef*de**3,hb,hbU,time.time()-t0),flush=True)
