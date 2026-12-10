import os
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
import numpy as np
rng=np.random.default_rng(1)
# 1) sup_k formula, brute force
err=0
for _ in range(200):
    kb,t,g,s2=rng.normal(),abs(rng.normal())*0.3,rng.normal(),abs(rng.normal())+0.1
    if 1-2*t*s2<=0.05: continue
    K=np.linspace(-60,60,2000001); F=t*K**2-g*K-(K-kb)**2/(2*s2)
    err=max(err,abs(F.max()-(t*kb**2-g*kb+g**2*s2/2)/(1-2*t*s2)))
print('supk err',err)
# 2) a2 algebra with numeric second derivatives (central differences)
for A0,k0,Vy,kap in ((0.7281,0.73,0.62,0.9),(0.3,1.1,0.4,0.5)):
    yb=2-k0; D=yb+Vy-2
    def pi(q):
        u=A0*q; fp=u*u/(2*(1+u)); tau=u*u/k0**2; beta=fp/k0; gam=-fp*(1+u)/k0+2*tau*k0; l0=u**3/6-u**4/8-u*u
        return np.array([beta,gam,tau,l0])
    h=1e-4; half2=(pi(h)+pi(-h)-2*pi(0))/(2*h*h)
    a2=kap*D/2+(-Vy)*half2[0]-(2-yb)*half2[1]+(2-yb)**2*half2[2]-half2[3]
    print('half pi2',half2,'expected',A0**2/(2*k0),3*A0**2/(2*k0),A0**2/k0**2,-A0**2,' a2-DB/2',a2-D/2*(kap-A0**2/(2-yb)))
# 3) eps_l = 0 check
f=lambda x: 0.5*(np.log1p(x)-x+x*x/2)
worst=-1
K=np.linspace(1e-4,4.5,700)[:,None]; M=K*np.linspace(0,4.5,700)[None,:]; phi=f(np.clip(M/K-1,0,1))
for A0v in (0.3,0.7281,1.0):
  for qq in np.linspace(1e-3,0.15/A0v,20):
    for k0v in np.linspace(0.3,2.5,23):
      uu=A0v*qq; fpv=uu*uu/(2*(1+uu)); tv=uu*uu/k0v**2; bv=fpv/k0v; gv=-fpv*(1+uu)/k0v+2*tv*k0v; l0v=uu**3/6-uu**4/8-uu*uu
      l=l0v+bv*M+gv*K-tv*K*K
      worst=max(worst,(l-phi).max())
print('max (l - phi0) over grid:',worst)
print('4*tau max (u=.15,k0>=.6):', 4*0.15**2/0.6**2)
