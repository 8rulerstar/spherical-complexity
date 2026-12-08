"""[수치만] Direct quadrature of a quartic dual and an altered one-site target."""
import argparse,math,csv
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import logsumexp,ndtr,xlogy
from scipy.optimize import root,minimize_scalar,brentq
P=Path(__file__).absolute().parent
def setup(e,b,k0,n):
    d,h=2.3,1.82;m=2*e;v=2-m-1e-5;M=m*m+v
    x,w=leggauss(n);x=b+(x+1)*(9-b)/2;w=w*(9-b)/2
    psi=((x-b-d)**2-h)**2;nrm=np.log(w)-math.log(2*math.pi)/2
    def one(t):
        s=nrm-(x-e)**2/2+t[0]*x+t[1]*x*x-k0*psi
        lp=logsumexp(s);wt=np.exp(s-lp);return wt@x,wt@(x*x),wt@psi,lp
    fit=root(lambda t:np.array(one(t)[:2])-[m,M],[2,-.4],tol=2e-11);l,g=fit.x;assert np.linalg.norm(fit.fun)<1e-8
    _,_,Y,lp=one([l,g]);J=math.log(2)-e*e/2+lp-l*m-g*M+k0*Y
    xx=x[:,None]+x;v2=x[:,None]**2+x*x;pp=psi[:,None]+psi;ww=(nrm[:,None]+nrm)
    def peak(q,k):
        def row(z,r,l,g):
            s=ww-0.5*math.log(1-r*r)-(xx-2*z)**2/(4*(1+r))-(x[:,None]-x)**2/(4*(1-r))+l*xx+g*v2-k*pp
            lp=logsumexp(s);wt=np.exp(s-lp);p=wt.sum(axis=1)
            return lp,p@x,p@(x*x),p@psi
        w=(1+q)/2;o=1-w
        def equations(t,score=False):
            zp,zm,l,g=t
            A,mp,sp,yp=row(zp,q,l,g);B,mm,sm,ym=row(zm,-q,l,g)
            if score:return math.log(2)-xlogy(w,w)-xlogy(o,o)-(zp*zp+zm*zm)/2+w*A+o*B-2*l*m-2*g*M+2*k*Y-2*J, 2*(Y-w*yp-o*ym), max(2*g+4*k*h,2*g)
            return [mp-2*zp,mm-2*zm,w*mp+o*mm-m,w*sp+o*sm-M]
        ans=root(equations,[e*(1+.3*q),e*(1-.3*q),l,g],tol=1e-10);assert np.linalg.norm(ans.fun)<1e-7
        return equations(ans.x,True)
    def optimal(q):
        ans=minimize_scalar(lambda k:peak(q,k)[0],bounds=(0,.09),method='bounded',options={'xatol':1e-6})
        V,der,H=peak(q,ans.x);return V,ans.x,H
    return J,optimal
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--n',type=int,default=40);args=ap.parse_args()
    with (P/f'quadrature-{args.n}.csv').open('w') as f:
        w=csv.writer(f);w.writerow(['e','b','one_k','J','q','quartic_dual_min','pair_k','curvature_upper'])
        for e,b in ((.75,.04),(.75,.06),(.75,.075),(.75,.08),(.7507,.08),(.7507,.09),(.751,.1),(.7515,.10),(.752,.10)):
            for k0 in (0,.005,.015):
                J,opt=setup(e,b,k0,args.n)
                if J<=0:continue
                rec=[]
                for q in (.72,.75,.78,.80,.83,.86,.89,.92,.95):
                    v,k,H=opt(q);rec.append((v,q,k,H));w.writerow((e,b,k0,J,q,v,k,H))
                print(e,b,k0,'J',J,'largest in grid',max(rec),flush=True);f.flush()
