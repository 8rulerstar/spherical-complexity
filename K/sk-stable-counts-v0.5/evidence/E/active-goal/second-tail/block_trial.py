"""Stationarity search with separate multipliers for the agreeing and flipped block means."""
from histogram_tilt import *
from scipy.special import logsumexp,log_ndtr
from scipy.optimize import root
def ftn(f,z):
    r,T,lp,lm,alpha,g=z;l=np.array([lp,lm])[:,None]
    q=1-2*f;u=2*f*r;Q=4*f*(1-f);D=Q-(1-t)*u*u/v
    if D<=0 or 1-2*g*D<=0:return 1.e1
    bse=q*x+u*(1+(a-(1-t)*T)*(x-m)/v)
    mu=np.array([bse+2*f*T,-bse+(1+q)*T])
    den=1-2*g*D;c=mu-m;u0=l+2*g*c
    k=l*(mu-x)+g*(c*c-(x-m)**2)+D*u0*u0/(2*den)-np.log(den)/2+log_ndtr((mu+D*u0/den-b)*np.sqrt(den/D))
    k[1]+=alpha*(x-m+r)
    u,vv=logsumexp(k+np.log(ww),axis=1)
    return -f*np.log(f)-(1-f)*np.log1p(-f)+(1-f)*u+f*vv-T*T/2
for f in [.003,.0035,.004,.005,.006,.008,.01]:
    def grad(z):
        eps=1e-6;return np.array([(ftn(f,z+s)-ftn(f,z-s))/(2*eps) for s in eps*np.eye(6)])
    res=root(grad,[1.51-2.04*np.sqrt(f),1.1*np.sqrt(f),.01,1.24,0.,-.1],tol=1e-8)
    print(f,ftn(f,res.x),res.x,np.max(abs(grad(res.x))),flush=True)
