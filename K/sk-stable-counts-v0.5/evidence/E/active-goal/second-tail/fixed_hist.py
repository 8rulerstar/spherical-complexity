"""Discrete exponential histogram trials for a sharper terminal overlap upper."""
from histogram_tilt import *
from scipy.special import logsumexp
theta=np.array([-.95,-.77,-.587,-.399,-.231,-.095,-.017,0.,-.024,-.062,-.091,-.102,-.074])
hidx=np.searchsorted(cuts,x,side='right')-1
def site(f,r,T,theta,eta,alpha,xi,raw=True):
    q=1-2*f;u=2*f*r;Q=4*f*(1-f);D=Q-(1-t)*u*u/v
    if D<=0:return -100.
    sd=np.sqrt(D);mu=q*x+u*(1+(a-(1-t)*T)*(x-m)/v)
    p=[]
    for M,l in [(mu+(1-q)*T,0.),(-mu+(1+q)*T,eta)]:
        h=(cuts[None,:]-(M+l*D)[:,None])/sd
        C=np.diff(ndtr(h),axis=1)
        C=np.where(h[:,:-1]>0,ndtr(-h[:,:-1])-ndtr(-h[:,1:]),C)
        p.append((C@np.exp(theta))*np.exp(-theta[hidx]+l*(M-x)+l*l*D/2))
    p[1]*=np.exp(alpha*(x-m+r))
    if raw:
        return ww@np.log(p[0]+np.exp(xi)*p[1])-f*xi-T*T/2
    else:
        return -f*np.log(f)-(1-f)*np.log1p(-f)+(1-f)*np.log(ww@p[0])+f*np.log(ww@p[1])-T*T/2
def at(f,r,T,raw):
    results=[]
    for gain in [.9,1.,1.1]:
        for eta in [1.,1.5]:
            for alpha in [-1.,0.,1.,2.]:
                for xi in ([0.,-.4,-.6,-.75] if raw else [0.]):
                    val=site(f,r,T,theta*gain,eta,alpha,xi,raw)
                    results.append((val,(gain,eta,alpha,xi)))
    return min(results)
if __name__=='__main__':
    for f,r,T in [(0.003,1.4064,.05748),(.004,1.3869,.0682),(.005,1.3692,.07787),(.006,1.3529,.08685)]:
        print(f,'pre-log',at(f,r,T,True),'separate Jensen',at(f,r,T,False),flush=True)
