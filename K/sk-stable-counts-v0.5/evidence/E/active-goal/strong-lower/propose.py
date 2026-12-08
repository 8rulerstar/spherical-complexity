"""Floating dual proposals for the moment-gated .75 slice."""
import csv,sys
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import logsumexp
from scipy.optimize import root
P=Path(__file__).absolute().parent;E=P.parents[1]
sys.path.insert(0,str(E/'pair'))
from rescue import one,solve
def run(b):
    e=.75;l0,g0,J,M=one(e,b,1e-5)
    wp=np.array([e,e,l0,g0]);x,w=leggauss(48);x=b+(x+1)*(9-b)/2;w=w*(9-b)/2
    px=((x-b-2.3)**2-1.82)**2
    sx=x[:,None]+x;xx=x[:,None]**2+x*x;dif=(x[:,None]-x)**2
    ww=np.log(w)[:,None]+np.log(w)-np.log(2*np.pi)
    rows=[]
    for q in [*(np.arange(500)*.002+.001),.9993,.9995,.9997]:
        wp,_,err=solve(e,b,M,q,wp)
        assert err<1e-6
        trial=wp
        k=.022
        if .5<q<.95:
            def sys(t):
                shift1,shift2,l,g=t;lm=[];sm=[]
                for z,r in ((shift1,q),(shift2,-q)):
                    s=ww-0.5*np.log(1-r*r)-(sx-2*z)**2/(4*(1+r))-dif/(4*(1-r))+l*sx+g*xx-k*(px[:,None]+px)
                    ww0=np.exp(s-np.max(s)).sum(axis=0);p=ww0/ww0.sum();lm.append(p@x);sm.append(p@(x*x))
                t0=(1+q)/2
                return np.array([lm[0]-2*shift1,lm[1]-2*shift2,t0*lm[0]+(1-t0)*lm[1]-1.5,t0*sm[0]+(1-t0)*sm[1]-M])
            fit=root(sys,wp,tol=1e-11);assert abs(fit.fun).max()<1e-7
            trial=fit.x
        rows.append((f'{q:.6f}',*wp,*trial,k))
    with (P/f'trials-{b}.csv').open('w') as f:
        w=csv.writer(f);w.writerow(['q','zp','zm','l','g','fzp','fzm','fl','fg','k']);w.writerows(rows)
    print(b,J,len(rows),flush=True)
if __name__=='__main__':
    for b in (.075,.06):run(b)
