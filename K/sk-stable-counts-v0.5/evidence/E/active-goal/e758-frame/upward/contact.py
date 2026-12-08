from screen import *
from scipy.optimize import minimize_scalar,brentq
for n in [72,96,120]:
    start.init(p,n)
    def peak(e):
        full.e=e;full.m=2*e
        def fun(q):
            i=abs(cached[:,0]-q).argmin()
            return -full.fit(q,cached[i,2:4],n)[0]
        sol=minimize_scalar(fun,bounds=(.936,.951),method='bounded',options={'xatol':5e-10})
        return -sol.fun,sol.x
    e=brentq(lambda e:peak(e)[0],.75805,.758075,xtol=2e-13)
    print(n,e,peak(e),flush=True)
