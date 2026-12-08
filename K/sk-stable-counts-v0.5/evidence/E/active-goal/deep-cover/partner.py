"""High-overlap conditional neighbor test, auxiliary empirical one-site histogram."""
from math import sqrt
import numpy as np
from scipy.special import roots_legendre, log_ndtr
from scipy.optimize import minimize, root
m,v,a,b,L=1.51,.537,-.139,.055,8.5
J=.001480556
def data(n=130):
    p,w=roots_legendre(n)
    x=b+(1+p)*(L-b)/2
    t=(x-m)/.7
    potential=.26290415929043*t-.131386205766*t*t+.076*t**3-.0142*t**4
    wt=w*np.exp(-(x-m/2)**2/2+potential)
    return x,wt/wt.sum()
def evaluate(q,vec,data,components=False):
    eta,r,T,alpha=vec
    x,w=data;f=(1-q)/2;Q=1-q*q
    base=q*x+2*f*r*(1+a*(x-m)/v)
    cplus=(base+(1-q)*T-b)/sqrt(Q)
    cminus=(-base+(1+q)*T-b)/sqrt(Q)
    l1=log_ndtr(cplus)
    l2=log_ndtr(cminus)+eta+alpha*(x-(m-r))
    part=np.logaddexp(l1,l2)
    denom=-f*eta-.5*T*T
    val=w@part+denom
    sig=np.exp(l2-part)
    pdf=lambda z:np.exp(-z*z/2-.5*np.log(2*np.pi)-log_ndtr(z))
    hplus,hminus=(1-sig)*pdf(cplus),sig*pdf(cminus)
    grad=np.array([w@sig-f,
          w@((hplus-hminus)*2*f*(1+a*(x-m)/v)/sqrt(Q)+alpha*sig),
          w@(hplus*(1-q)/sqrt(Q)+hminus*(1+q)/sqrt(Q))-T,
          w@(sig*(x-(m-r)))])
    if components:return val,grad,r,T,eta,alpha
    return grad

if __name__=='__main__':
    d=data(190)
    start=[-.5,1.1,.1,.1]
    for q in (.82,.88,.92,.94,.95,.96,.97,.98,.985,.99,.995,.997,.999,.9997):
        sol=root(lambda x:evaluate(q,x,d),start,tol=1e-10)
        if sol.success:start=sol.x
        val,gg,*_=evaluate(q,sol.x,d,True)
        print(q,round(val,9),round(val-J,9),'r,T,eta,alpha',*np.round(sol.x[[1,2,0,3]],6),max(abs(gg)),flush=True)
