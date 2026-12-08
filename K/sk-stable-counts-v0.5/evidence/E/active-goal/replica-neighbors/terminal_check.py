"""Integrate the two last-site Gaussian fields before doing the four-spin sum."""
import numpy as np
from scipy.special import roots_hermitenorm,logsumexp
from numpy.polynomial.hermite_e import hermegauss
def run():
    z,w=roots_hermitenorm(34);w/=np.sqrt(2*np.pi)
    for B,Q,b1,f,fug in [(5.24,.9345,.8122,.00023243,.00089596),(4.,.57,1.3,.06,.17)]:
        b0=B-b1;q=1-2*f;cs=np.array([b0,b1])
        delta=np.array([[1-Q,q-Q],[q-Q,1-Q]])
        L=np.linalg.cholesky((cs[:,None]*cs[None,:])*delta)
        zz=(np.stack(np.meshgrid(z,z,indexing='ij'),axis=-1)@L.T).reshape(-1,2)
        wt=(w[:,None]*w[None,:]).ravel();lam= -np.log(fug)/2-b0*b1*(q-Q)
        pair_cost=(b0*b0+b1*b1+2*b0*b1*q*q-B*B*Q*Q)/4
        scalar_cost=B*B*(1-Q*Q)/4
        for h in [-.08,.28,1.77]:
            actual=[]
            for s in [-1,1]:
                for t in [-1,1]:
                    actual.append(np.log(wt@np.exp(s*zz[:,0]+t*zz[:,1]))+h*(b0*s+b1*t)+lam*s*t)
            val=logsumexp(actual)-lam*q-pair_cost
            base=B*B*(1-Q)/2-scalar_cost
            rec=base+np.log(2*np.cosh(B*h)+2*fug*np.cosh((b0-b1)*h))-f*np.log(fug)-2*f*b0*b1*(1-f-Q)
            assert abs(val-rec)<3e-13
            shift=2*f*b0*b1*(1-f-Q)
            assert abs(val-(rec+shift))>1.e-6
        print('full two-dimensional Gaussian and four signs passed; omitted cross term fails',B,Q,shift)
if __name__=='__main__':run()
