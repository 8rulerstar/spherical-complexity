"""All p>=6, t at D=0, x=sqrt(rho)."""
import numpy as np
from iv import IV,phi,Phi,log,sqrt
def evaluate(a):
    t=IV(a[:,0],a[:,1]); x=IV(a[:,2],a[:,3])
    m=phi(t)/Phi(t); u=t+m; r=m*u; v=1-r
    R=x.sqr(); d=1-R; j=1/x+x*r; b=u-j
    skip=(b.hi<(4*d*m).lo)
    b=IV(np.maximum(0,b.lo),np.maximum(0,b.hi))
    den=b+2*d*m
    n=d*m/den
    n=IV(np.maximum(0,np.nan_to_num(n.lo,nan=0)),np.minimum((IV(1)/6).hi,np.nan_to_num(n.hi,nan=1)))
    skip|=(n.lo>n.hi)
    n=IV(np.minimum(n.lo,n.hi),n.hi)
    W=R+2*d*n
    skip|=(W.lo>(2*R).hi)
    e=(W*j+2*d*(1-2*n)*m)/(2*sqrt(W))
    sig=log(2*Phi(t))+.5*m.sqr()-e.sqr()-R*b*(1-2*n)*m/(2*W)
    k=m*(u.sqr()-v); l=m*(3*u+m-u**3-4*m*u.sqr()-m.sqr()*u); z=R*r
    A=-IV(7)/12+2*z-1.5*z.sqr()-2*(x**3)*k/3+R.sqr()*(l-3*k.sqr()/v)/12
    A+=R**3*(k.sqr()/(2*v)-r*l/2+k.sqr()/6+x*k*l/3)
    A+=R**4*(l.sqr()/24+l*r.sqr()/4+r**4/4-r.sqr()*k.sqr()/(4*v))
    A+=(1-z).sqr()*(x**3*k/v-2*n/(1-2*n)).sqr()*b*(1-2*n)/(4*z*b*(1-2*n)/v+4*W*m)
    return skip,sig.lo,A.hi
ts=np.linspace(1.0625,4.625,129);xs=np.linspace(.1875,1,65)
boxes=np.array([(a,b,c,d) for a,b in zip(ts,ts[1:]) for c,d in zip(xs,xs[1:])])
best=1.; wor=-1.; passed=outside=0
for depth in range(28):
    rest=[]
    for i in range(0,len(boxes),8192):
        z=boxes[i:i+8192]; skip,sig,a=evaluate(z)
        ok=(sig>.085)&(a<-.03)&~skip
        passed+=int(ok.sum());outside+=int(skip.sum())
        if ok.any():best=min(best,sig[ok].min());wor=max(wor,a[ok].max())
        rest.append(z[~(skip|ok)])
    z=np.concatenate(rest)
    print(depth,passed,outside,len(z),best,wor,flush=True)
    if not len(z):print('PASS');break
    if len(z)>50000:print(z[:4]);raise SystemExit(1)
    i=depth%2*2
    aa,bb=z.copy(),z.copy()
    aa[:,i+1]=bb[:,i]=(z[:,i]+z[:,i+1])/2
    boxes=np.concatenate((aa,bb))
else:print(z[:4]);raise SystemExit(1)
