"""Maximize one-site rate subject to pointwise empirical pair inequalities."""
import numpy as np,sys
from scipy.optimize import minimize
from higher import evaluate
e=float(sys.argv[1])
par=np.array([.0527,.55089,.08322,-.01485,-.13848,0.,0.])
step=np.array([.03,.012,.008,.002,.04,.001,.00015])
seed=np.zeros(7)
cache={}
qs=[.22,.4,.55,.67,.74,.82,.89,.935,.963]
def get(z):
    key=tuple(z)
    if key in cache:return cache[key]
    b,v,c3,c4,a,c5,c6=par+step*z
    try:
        J,s=evaluate(e,b,v,c3,c4,a,qs,shape5=c5,shape6=c6)
        R=np.array([c[0] for c in s])
        if np.any(~np.isfinite(R)):raise ValueError
        k=1-v/2-a*2*e+a*a;h=(1-a*a)/2;B=-a*np.sqrt(v);d=np.sqrt(v)*(2*e-2*a)
        sq=-v+(h*d*d-2*B*d*v+k*v*v)/(4*(k*h-B*B))
        out=(J*100,100*np.r_[-.05*(sq+.0003),-R-.000018])
    except (ValueError,AssertionError):out=(-1,np.zeros(len(qs)+1)-1)
    cache[key]=out;return out
if __name__=='__main__':
    ans=minimize(lambda z:-get(z)[0],seed,method='SLSQP',bounds=list(zip([-1.65,-4,-4,-4,-4,-2.5,-2.5],[2.0,4,4,4,2.7,2.5,2.5])),constraints=({'type':'ineq','fun':lambda z:get(z)[1]},),options={'maxiter':60,'ftol':1e-9,'eps':3e-5})
    print(ans.success,ans.message,'evaluations',len(cache),'parameters',par+step*ans.x,'single and slacks',get(ans.x),flush=True)
