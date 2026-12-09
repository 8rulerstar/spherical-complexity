# e_t (D=0), D'(e_t), k_t=V_y(e_t), cubic coefficient D'^3/(6 k_t^3); SK check at c=1.  [Num]
import sys; sys.path.insert(0,'.')
from mixspec import *
# SK (c=1): D=2e+V-2, V=1-s(t+s), t+s=2e
def Dsk(e): t=t_of(2*e); s=s_of(t); return 2*e+1-s*(t+s)-2
ec=brentq(Dsk,0.3,0.76,xtol=1e-14); h=1e-5; dD=(Dsk(ec+h)-Dsk(ec-h))/(2*h); Vc=2-2*ec
print('SK c=1: e_c=%.10f D\'=%.8f V_c=%.8f coef=%.8f'%(ec,dD,Vc,dD**3/(6*Vc**3)))
# also: K-minimizer check
m=Mix(0.9,3); S,hb=m.ann(0.7); r=m.r_of(0.7,hb); V=m.Vy(hb,r)
print('check K(V)=K0: K0=%.10f K(Vy)=%.10f K(Vy+.01)=%.10f'%(m.K0(hb,r)[0],m.K(hb,r,V)[0],m.K(hb,r,V+.01)[0]))
for (c,p) in [(0.999,3),(0.99,3),(0.95,3),(0.9,3),(0.8,3),(0.9,4),(0.8,4),(0.9,6),(0.8,6),(0.6,6)]:
    m=Mix(c,p); Df=lambda e:m.D(e)[0]
    et=brentq(Df,0.55,0.9,xtol=1e-11)
    h=1e-4; dD=(Df(et+h)-Df(et-h))/(2*h)
    D0,hb,r,S=m.D(et); k=2-hb
    print('c=%.3f p=%d e_t=%.8f Sigma(e_t)=%.6f hb=%.6f r=%.6f k_t=%.6f D\'=%.6f coef=D\'^3/(6k^3)=%.6f'%(c,p,et,S,hb,r,k,dD,dD**3/(6*k**3)),flush=True)
