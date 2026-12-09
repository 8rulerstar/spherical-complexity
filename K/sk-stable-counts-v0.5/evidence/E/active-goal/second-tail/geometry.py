"""Covariance checks for the additional scalar squared-bond constraint."""
import numpy as np
from scipy.stats import chi
from scipy.linalg import null_space

def run():
    rng=np.random.default_rng(89311);n=16;f=.25
    u=np.ones(n)/np.sqrt(n);s=np.ones(n);s[:4]=-1;t=s/np.sqrt(n)
    q=float(t@u);Q=1-q*q
    w=t-q*u
    w=.74*w/np.linalg.norm(w)+.6*null_space(np.stack((u,t)))[...,0]
    w/=np.linalg.norm(w)
    alpha=w@t;z=t-q*u-alpha*w;R=z@z
    P=np.eye(n)-np.outer(u,u)-np.outer(w,w)
    for tau in (.4,.72,1.):
        D=R+tau*alpha**2
        beta=z+tau*alpha*w
        c=D*P+np.outer(z,z)+tau*alpha*(np.outer(z,w)+np.outer(w,z))+tau*R*np.outer(w,w)
        raw=D*np.eye(n)+np.outer(beta,beta)
        plus=D*np.outer(u,u)+((1-tau)*R+tau*(1+tau)*alpha**2)*np.outer(w,w)
        assert np.max(np.abs(raw-c-plus))<8e-16
        assert np.linalg.eigvalsh(plus).min()>-1e-13
        if tau!=1:
            bad=Q*np.eye(n)+np.outer(beta,beta)
            assert np.max(np.abs(bad-c-plus))>.07
        # Sample a normalized b, as opposed to a variance substitution, plus a full
        # independent Gaussian compression. The scaled shell covariance has factor n/(n−2).
        alls=[]
        basis=null_space(np.vstack([u,w]))
        for batch in range(10):
            count=2000
            G=rng.normal(size=(count,n,n))
            G=(G+np.transpose(G,(0,2,1)))/np.sqrt(2)
            nz=rng.normal(size=(count,n-2))
            column=np.sqrt(tau*n)*(nz/np.linalg.norm(nz,axis=1)[:,None])@basis.T
            alls.append((np.einsum('kij,j->ki',G,z)@P)+alpha*column+(column@z)[:,None]*w)
        emp=np.concatenate(alls);cov=(emp.T@emp)/len(emp)
        theo=R*P+np.outer(z,z)+(tau*n/(n-2))*(alpha**2*P+R*np.outer(w,w)+alpha*(np.outer(z,w)+np.outer(w,z)))
        rel=np.linalg.norm(cov-theo)/np.linalg.norm(theo)
        assert rel<.045
        print('tau, alpha, D, moment relative error',tau,alpha,D,rel)
    for n in (20,100,1000,5000):
        pr=chi.cdf(np.sqrt(n)*(1+1/n),n-2)-chi.cdf(np.sqrt(n)*(1-1/n),n-2)
        assert .96<pr*np.sqrt(n)<1.2
        print('dimension',n,'central radius shell mass times sqrt(n)',pr*np.sqrt(n))
if __name__=='__main__':run()
