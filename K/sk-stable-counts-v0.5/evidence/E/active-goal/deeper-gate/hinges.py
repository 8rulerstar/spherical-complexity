"""Primal two-replica entropy at stationary tilted row densities, with both Rayleigh gates."""
from scipy.special import roots_legendre, roots_laguerre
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


def evaluate(e,b,v,k3,k4,a,qvals,mode='leg',audit=0,shape5=0.,shape6=0.,cap=5.25,shape_hinges=None):
    L=cap
    knots=np.array([-1.72,-1.34,-.90,-.43,.08,.63,1.28,2.05])
    xb=2*e+.7*knots
    cuts=np.r_[b,xb[(xb>b)&(xb<L)],L]
    xx,ww=roots_legendre(10 if mode=='leg' else 17)
    x=np.concatenate([le+(xx+1)*(ri-le)/2 for le,ri in zip(cuts,cuts[1:])])
    lw=np.log(np.concatenate([ww*(ri-le)/2 for le,ri in zip(cuts,cuts[1:])]))-.5*np.log(2*np.pi)
    z=(x-2*e)/.7;B=np.array([z**i for i in range(1,5)])
    Bx=np.array([z**5,z**6])
    m=2*e
    base=lw-(x-e)**2/2+k3*B[2]+k4*B[3]+shape5*Bx[0]+shape6*Bx[1]
    scall=np.zeros(4) if shape_hinges is None else np.asarray(shape_hinges)
    Hshape=np.array([np.maximum(0,z-k) for k in knots[[0,2,4,6]]])
    add=scall@Hshape;base+=add
    def one(t,full=False):
        h=base+t@B[:2]
        lp=logsumexp(h)
        features=B@np.exp(h-lp)
        if full:return lp,features
        return features[:2]-[0,v/.49]
    r=root(one,[.55,-.3],tol=5e-10)
    assert abs(one(r.x)).max()<1e-7
    lp,tar=one(r.x,True);p0=np.r_[r.x,k3,k4]
    mu=np.exp(base+r.x@B[:2]-lp)
    J=np.log(2)-e*e/2+lp-p0@tar-shape5*(mu@Bx[0])-shape6*(mu@Bx[1])-mu@add
    # Rotate degree-five and degree-six moments against all lower monomials.
    X=np.vstack([np.ones_like(x),B,Bx,*[np.maximum(0,z-k) for k in knots]])
    _,R=np.linalg.qr(np.sqrt(mu[:,None])*X.T)
    extras=np.linalg.solve(R.T,X)[5:]
    target_potential=p0@B+shape5*Bx[0]+shape6*Bx[1]+add
    B=np.vstack([B,extras])
    tar=B@mu
    design=np.vstack([np.ones_like(x),B]).T
    fitted=np.linalg.lstsq(design,target_potential,rcond=None)[0]
    assert np.max(np.abs(design@fitted-target_potential))<1e-7
    p0=fitted[1:]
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
        def jac(t):
            A,C=t[-2:]
            _,gr,mu,S=gate(q,A,C,m,v,a)
            eps=1e-24
            hess=np.stack([gate(q,A+1j*eps,C,m,v,a)[1].imag/eps,gate(q,A,C+1j*eps,m,v,a)[1].imag/eps],axis=1)
            z=(m+sign*A*np.sqrt(v)/(1+sign*q))/2
            pot=t[:-2]@B;field=pot[:,None]+pot;nbo=B.shape[0]
            Bs=(B[:,None,:]+B[:,:,None]).reshape(nbo,-1)
            xx=xsum.ravel();cross=mprod.ravel()
            obs=np.vstack([Bs/2,xx,cross])
            joint=np.zeros((nbo+2,nbo+2))
            for i,sg in enumerate(sign):
                ll=base2[i]+field-(xsum-z[i])**2/(1+sg*q)+sg*(gr[0]*xsum/np.sqrt(v)+gr[1]*mprod/v)
                mass=np.exp(ll.ravel()-logsumexp(ll))
                dzA=sg*np.sqrt(v)/(2*(1+sg*q))
                a0=2*dzA*(xx-z[i])/(1+sg*q)+sg*(hess[0,0]*xx/np.sqrt(v)+hess[1,0]*cross/v)
                a1=sg*(hess[0,1]*xx/np.sqrt(v)+hess[1,1]*cross/v)
                der=np.vstack([Bs,a0,a1])
                center=obs@mass
                cov=(obs-center[:,None])@(der*mass).T
                joint[:-2]+=fr[i]*cov[:-2]
                joint[-2]-=fr[i]*sg*cov[-2]/np.sqrt(v)
                joint[-1]-=fr[i]*sg*cov[-1]/v
            joint[-2:,-2:]+=np.eye(2)
            return joint
        init=np.r_[p0,np.sqrt(v)*q,(1-v)*q]
        cand=[]
        starts=[xp,init]
        if audit:
            rng=np.random.default_rng(91+round(100*q))
            for i in range(audit):
                A=rng.uniform(-.6,.8)*np.sqrt(1-q*q)
                u=A*A/(1-q*q)
                C=rng.uniform(-.85,.85)*(1-u)-q*u
                starts.append(np.r_[p0+rng.normal(0,[.06,.03,.005,.002,.0002,.0002]),A,C])
        for start in starts:
            if start is None:continue
            fit=root(eq,start,jac=jac,tol=5e-10)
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
    for v,a in [(.549,-.118),(.547,-.124),(.547,-.13),(.55,-.132),(.55,-.14),(.553,-.146)]:
        for k3,k4 in [(.0845,-.01465),(.083,-.0148)]:
            qs=[.04,.2,.45,.65,.76,.84,.9,.94,.97]
            J,s=evaluate(.758,.047,v,k3,k4,a,qs)
            print(v,a,k3,k4,'J',J,'excesses',[round(r[0],7) for r in s],flush=True)
