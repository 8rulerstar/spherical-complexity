"""Floating cross-check in the angular coordinate with explicit covariance solve."""
import math
import numpy as np
from scipy.special import roots_legendre

p,u=24,.01
s=u/(1+u)
r=1-s
m=2-s
z=m*u*(1+2*(p-1)*u/p)/(2+p*u)
knots=[0.,s/8,s/2,2*s,6*s,.2,.5,1.5,math.pi]
for order in (48,96):
    nodes,weights=roots_legendre(order)
    th=np.concatenate([(b+a+(b-a)*nodes)/2 for a,b in zip(knots,knots[1:])])
    w=np.concatenate([(b-a)*weights/2 for a,b in zip(knots,knots[1:])])
    d=4*np.sin(th/2)**2
    rho=(2/math.pi)*np.sin(th)**2*w
    mu=(2*s/math.pi)*np.cos(th/2)**2/(s*s+r*d)*w
    assert abs(sum(rho)-1)<1e-12 and abs(sum(mu)-1)<1e-12
    f=mu/rho
    h=(795-1141*d/s+47398*d*d/s)*s**3*f
    k=h/(.5+np.hypot(.5,h))
    q=mu@k;l1=mu@(d*k);l2=mu@(d*d*k)
    long=s*q-l1
    Q=1-q*q;b=u/p;cor=q**(p-1)
    perp=s-long**2/Q
    cross=l2-2*s*l1+s*s*q +q*long**2/Q
    M=np.array([[b*(1+q**p),u*cor*np.sqrt(Q)],
                [u*cor*np.sqrt(Q),u*(1-q**p+(p-1)*Q*q**(p-2))]])
    y=np.array([z,-long/math.sqrt(Q)])
    gain=z*z/b+long*long/(Q*u) - y@np.linalg.solve(M,y)
    gain+=-.5*np.log1p(-cor**2)+(cor*cross-cor**2*perp)/(u*(1-cor**2))
    entropy=.5*(rho@np.log1p(-k*k))
    assert 6.0154440e-6<gain+entropy<6.0154466e-6
    print(f'{order} nodes per angular panel; q={q:.15g}, entropy={entropy:.15g}, gain={gain:.15g}, excess={gain+entropy:.15g}')
