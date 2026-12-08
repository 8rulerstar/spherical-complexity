"""Relative entropy cost of missing one or several near-diagonal vector trials."""
from trials import *
from scipy.special import roots_legendre,logsumexp
from scipy.optimize import minimize
def spec(e):
    m=2*e
    def shape(u):
        prec=1+u*u/((1+u)*(2-m));x=brentq(lambda x:x+np.exp(-x*x/2-log_ndtr(x))/np.sqrt(2*np.pi)-m*np.sqrt(prec),0,4)
        return x,(1-(m*np.sqrt(prec))*(m*np.sqrt(prec)-x))/prec,prec
    u=brentq(lambda u:(2-m)*(1+u)-shape(u)[1],0,.98);t,v,prec=shape(u)
    x,w=roots_legendre(320);x=(x+1)*5;w*=5*np.exp(-prec*(x-t/np.sqrt(prec))**2/2)*np.sqrt(prec/(2*np.pi))/ndtr(t);w/=w.sum()
    return x,w
def run(e):
    s=Trial(e);B,Q=s.B,s.q[-1];x,w=spec(e);lw=np.log(np.maximum(1e-300,w));m=2*e
    frs=[.03,.05,.10,.15,.2,.25,.35,.5,.65];bs=B*np.array(frs);D=np.exp(-2*bs[:,None]*x)
    caps=np.array([s.slope(b)*np.exp(-2*b*(B-b)*(1-Q)) for b in bs]);ref=np.r_[0.,caps]
    def solve(qs):
        idx=[j for j,k in enumerate(frs) if k in qs]
        Y=np.vstack([x-m,caps[idx,None]-D[idx]]);target=np.r_[0.,np.zeros(len(idx))]
        def fun(z):
            t=z@Y+lw;L=logsumexp(t);return L-z@target,Y@np.exp(t-L)-target
        opt=minimize(fun,np.zeros(len(idx)+1),jac=True,bounds=[(None,None)]+[(0,None)]*len(idx),method='L-BFGS-B',options={'ftol':1e-14,'gtol':1e-10,'maxiter':700})
        return -opt.fun,opt.x
    for f in frs:
        val,z=solve([f]);print('one',e,f,val,flush=True)
    print('all',e,solve(frs),flush=True)
if __name__=='__main__':
    for e in [.760,.762,.763]:run(e)
