"""Primal two-replica entropy at stationary tilted row densities, with both Rayleigh gates."""
from profile import grid
import sys
import numpy as np
from scipy.optimize import root
from scipy.special import logsumexp


def gate(q,A,C,m,v,a):
    t=1-q*q
    u=A*A/t
    du=np.array([2*A/t,0.])
    B=C+q*u
    dB=q*du+np.array([0.,1.])
    L=1-u
    S=L**2+B**2
    mu=m*u+2*np.sqrt(v)*A*(B-q)/t
    dmu=m*du+2*np.sqrt(v)*(np.array([B-q,0.])+A*dB)/t
    dS=-2*L*du+2*B*dB
    G=a*a/2-(mu-a)**2/(2*S)
    grad=-(mu-a)*dmu/S + (mu-a)**2*dS/(2*S**2)
    return G,grad,mu,S


def evaluate(e,b,v,k3,k4,a,qvals,mode='leg',audit=0):
    x,lw,B=grid(b,e,mode)
    m=2*e
    base=lw-(x-e)**2/2+k3*B[2]+k4*B[3]
    def one(t,full=False):
        h=base+t@B[:2]
        lp=logsumexp(h)
        features=B@np.exp(h-lp)
        if full:return lp,features
        return features[:2]-[0,v/.49]
    r=root(one,[.55,-.3],tol=5e-10)
    assert abs(one(r.x)).max()<1e-7
    lp,tar=one(r.x,True);p0=np.r_[r.x,k3,k4]
    J=np.log(2)-e*e/2+lp-p0@tar
    xsum=(x[:,None]+x)/2
    mprod=(x[:,None]-m)*(x-m)
    xd2=(x[:,None]-x)**2
    out=[]
    xp=None
    for q in qvals:
        fr=np.array([(1+q)/2,(1-q)/2])
        sign=np.array([1.,-1.])
        base2=[lw[:,None]+lw-.5*np.log(1-q*q)-xd2/(4*(1-r)) for r in (q,-q)]
        def eq(t,ret=False):
            A,C=t[-2:]
            G,grad,mu,S=gate(q,A,C,m,v,a)
            z=(m+sign*A*np.sqrt(v)/(1+sign*q))/2
            pot=t[:-2]@B
            field=pot[:,None]+pot
            P=[];means=[];moms=[];covs=[]
            for i in range(2):
                ll=base2[i]+field-(xsum-z[i])**2/(1+sign[i]*q)+sign[i]*(grad[0]*xsum/np.sqrt(v)+grad[1]*mprod/v)
                lp=logsumexp(ll)
                wt=np.exp(ll-lp);w=wt.sum(axis=0)
                means.append(w@x);moms.append(B@w);covs.append(np.sum(wt*mprod))
                P.append(lp)
            dA=fr@(sign*np.array(means))/np.sqrt(v)-q*m/np.sqrt(v)
            dC=fr@(sign*np.array(covs))/v
            if ret:
                R=np.log(2)-fr@np.log(fr)-(z@z)/2+fr@P-2*t[:-2]@tar
                R-=grad[0]*(A+q*m/np.sqrt(v))+grad[1]*C
                return R-2*J+G,mu,A,C,G,t
            return np.r_[fr@np.array(moms)-tar,A-dA,C-dC]
        init=np.r_[p0,np.sqrt(v)*q,(1-v)*q]
        cand=[]
        starts=[xp,init]
        if audit:
            rng=np.random.default_rng(91+round(100*q))
            for i in range(audit):
                A=rng.uniform(-.6,.8)*np.sqrt(1-q*q)
                u=A*A/(1-q*q)
                C=rng.uniform(-.85,.85)*(1-u)-q*u
                starts.append(np.r_[p0+rng.normal(0,[.06,.03,.005,.002]),A,C])
        for start in starts:
            if start is None:continue
            fit=root(eq,start,tol=5e-10)
            if max(abs(eq(fit.x)))<5e-7:
                cand.append(eq(fit.x,True))
                if not audit:break
        if not cand:
            out.append((np.nan,)*5);xp=None
        else:
            best=max(cand,key=lambda z:z[0])
            out.append(best[:-1]);xp=best[-1]
    return J-a*a/4,out


if __name__=='__main__':
    qs=[.04,.15,.4,.6,.72,.82,.88,.93,.96,.98]
    for v in (.486,.50,.52,.55,.58):
        for a in (-.04,-.08,-.12,-.16):
            J,s=evaluate(.755,.001,v,.03,-.008,a,qs)
            print(f'v={v} a={a} J={J:.6f}',' '.join(f'{r[0]:+.5f}' for r in s),flush=True)
