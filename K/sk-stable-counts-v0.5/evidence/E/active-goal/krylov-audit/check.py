"""Critical constant, Schur coefficient and finite-dimensional projection diagnostics."""
from flint import arb as A,ctx
import numpy as np
ctx.prec=160
def single(t):
    s=(-t*t/2).exp()/((A(2)*A.pi()).sqrt()*((-t/A(2).sqrt()).erfc()/2))
    m=t+s
    return s,m,1-s*m
l,r=A('1.08'),A('1.09')
def res(t):
    _,m,v=single(t);return m+v-2
assert res(l)<0<res(r)
for i in range(100):
    mid=(l+r)/2
    if res(mid)>0:r=mid
    else:
        assert res(mid)<0
        l=mid
t=l.union(r);s,m,v=single(t)
mom=[A(1),m]
for k in range(2,5):mom.append(t*mom[-1]+(k-1)*mom[-2])
kap=mom[4]-mom[2]**2-(mom[3]-m*mom[2])**2/v
dp=2+2*s*(m*m-v)/v
fixed=dp*dp/(2*kap);joint=dp*dp/(2*(kap+2*v*v))
C=m*v.sqrt()/(2-v)
a1=m*C*C+2*v.sqrt()*C*(v-1)
assert a1.overlaps(v*v) and joint<A('2.68220') and joint>A('2.68219')
print('e_c',m/2,'v_c',v,'coefficient at linear a',a1)
print('variance only',fixed,'joint',joint,'shifted upper 2.68219 FAIL')
for q,c,j in [(.21,.18,.27),(-.13,-.22,.34)]:
    h=1-q*q;v=.581;m=1.412
    u=np.array([1.,0.,0.,0.]);y=np.array([q,np.sqrt(h),0.,0.])
    w=np.array([0,c/np.sqrt(h),np.sqrt(1-c*c/h),0])
    y0=c; y1=-q*c/np.sqrt(h); y2=(j-w[1]*y1)/w[2]
    wp=np.array([y0,y1,y2,np.sqrt(1-y0*y0-y1*y1-y2*y2)])
    U=np.column_stack([u,y]);Z=np.column_stack([m*u+np.sqrt(v)*w,m*y+np.sqrt(v)*wp])
    V=np.linalg.pinv(U);P=U@V;T=Z@V;M=T+T.T-P@T
    mu=m*c*c/h+2*np.sqrt(v)*c*(j-q)/h+2*q*np.sqrt(v)*c**3/h**2
    Q=np.eye(4)-P
    assert np.max(abs(M-M.T))<1e-12 and np.max(abs(M@U-Z))<1e-12
    assert max(abs(z@M@z-mu) for z in (w,wp))<1e-13
    assert abs(w@Q@wp-j-q*c*c/h)<1e-13
    assert abs(w@Q@wp-j+q*c*c/h)>1e-4
    print('direct projection',q,mu,w@Q@wp,'cross sign mutation FAIL')
