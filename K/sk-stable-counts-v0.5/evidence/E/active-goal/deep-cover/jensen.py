from partner import *
from scipy.special import ndtr, logsumexp
def fun(q,z,dat):
    r,T,alpha=z
    x,w=dat; f=(1-q)/2;Q=1-q*q
    base=q*x+2*f*r*(1+a*(x-m)/v)
    plus=ndtr((base+(1-q)*T-b)/sqrt(Q))
    minus=log_ndtr((-base+(1+q)*T-b)/sqrt(Q))+alpha*(x-(m-r))
    return -f*np.log(f)-(1-f)*np.log1p(-f)+(1-f)*np.log(w@plus)+f*logsumexp(np.log(w)+minus)-T*T/2
if __name__=='__main__':
    dat=data(180)
    for q in (.98,.985,.99,.995,.998,.9997):
        def dx(z):
            eps=.000001; I=np.eye(3)*eps
            return np.array([(fun(q,z+w,dat)-fun(q,z-w,dat))/(2*eps) for w in I])
        sol=root(dx,[1.25,.1,0],tol=1e-8)
        print(q,fun(q,sol.x,dat)-J,sol.x,sol.success)
