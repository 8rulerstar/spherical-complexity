"""Two-band-coordinate conditional tilt with six Gram multipliers, in physical row units."""
import numpy as np
from math import sqrt, pi
from scipy.special import roots_hermitenorm, log_ndtr, logsumexp
from scipy.optimize import root
from pair_check import scalar

def run(p):
    m,v,t,alpha,_=scalar(p)
    d=2-m
    # A finite positive intra-band variance, of cubic size in the atom mass.
    width=p**3
    L=np.sqrt(p)*np.array([[1.,0.],[(d-width/2)/np.sqrt(v),width/np.sqrt(12*v)]])
    V=1/(alpha*v);x0=(t/np.sqrt(alpha)-m)/np.sqrt(v);low=-m/np.sqrt(v)
    Sigma=np.eye(2)-L.T@L;Inv=np.linalg.inv(Sigma);M=L@Inv@L.T;D=L@Inv
    z,gw=roots_hermitenorm(28);gw=gw/np.sqrt(2*pi)
    b=np.array(np.meshgrid(z,z,indexing='ij')).reshape(2,-1);w=(gw[:,None]*gw[None,:]).ravel()
    def quantities(th):
        ell,g=th[:2]
        mats=th[2:].reshape(2,2)
        lin=(D+mats)@b
        k=1/V+M[1,1]-2*g
        if k<=0:raise ValueError('conditional precision')
        logs=[];xs=[];squared=[]
        for s in (1,-1):
            center=(x0/V-M[0,1]+ell+s*lin[1])/k
            y=(center-low)*np.sqrt(k)
            ls=log_ndtr(y)
            logs.append(-M[0,0]/2+s*lin[0]-x0*x0/(2*V)+k*center*center/2-.5*np.log(V*k)+ls-log_ndtr(t))
            mills=np.exp(-y*y/2-np.log(2*pi)/2-ls)
            mean=center+mills/np.sqrt(k)
            xs.append(mean);squared.append(1/k+center*center+(center+low)*mills/np.sqrt(k))
        norm=logsumexp(logs,axis=0);pp=np.exp(np.asarray(logs)-norm)
        meanx=np.sum(pp*xs,axis=0);meanxx=np.sum(pp*squared,axis=0)
        EA=np.stack((pp[0]-pp[1],pp[0]*xs[0]-pp[1]*xs[1]))
        Lfit=(EA*w)@b.T
        scores=np.r_[meanx@w,meanxx@w-1,(Lfit-L).ravel()]
        logdensity=(norm-np.log(2)-.5*np.linalg.slogdet(Sigma)[1]-.5*np.sum(b*((Inv-np.eye(2))@b),axis=0))
        cost=g+np.sum(mats*L)-logdensity@w
        residual=EA-L@b
        return scores,cost,np.sqrt(np.sum(residual**2*w))
    init=np.zeros(6);sol=root(lambda th:quantities(th)[0],init,tol=1e-11)
    scores,cost,res=quantities(sol.x);rel=res/p**1.5
    assert np.max(np.abs(scores))<2e-14 and cost>0 and rel<1
    print('p',p,'max Gram residual',np.max(np.abs(scores)),'joint debit/p⁴',cost/p**4,'conditional residual mean RMS/p^(3/2)',rel)
    return cost/p**4
if __name__=='__main__':
    ratios=[run(p) for p in (.04,.02,.01,.005)]
    critical=.8409696946406162**2/48
    assert all(abs(y-critical)<abs(x-critical) for x,y in zip(ratios,ratios[1:]))
    print('critical normalized debit',critical)
