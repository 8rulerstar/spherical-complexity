"""Direct scalar Lanczos on the finite symmetric block matrix at fixed K."""
import numpy as np


def compressed(q,v,K,a=0.):
    m=2-v
    gram=np.eye(4)
    for i,j,z in [(0,1,q),(0,3,q*np.sqrt(v)),(1,2,q*np.sqrt(v)),(2,3,q*v)]:
        gram[i,j]=gram[j,i]=z
    coords=np.linalg.cholesky(gram).T
    model=np.zeros((2+2*(K+1),2+2*(K+1)))
    X=np.zeros((len(model),4)); X[:4,:]=coords
    U=X[:,:2]; W=X[:,2:]; H=m*U+np.sqrt(v)*W
    inv=np.linalg.inv(U.T@U); C=H@inv@U.T; P=U@inv@U.T
    model[:,:]=C+C.T-P@C
    for j in range(K+1):
        start=2+2*j
        model[start:start+2,start:start+2]+=a*np.eye(2)
        if j<K:
            sl=slice(start,start+2); t=slice(start+2,start+4)
            model[t,sl]+=np.eye(2); model[sl,t]+=np.eye(2)
    assert np.max(abs(model-model.T))<5e-15
    assert np.max(abs(model@U-H))<5e-15
    return model,U


def scalar(M,u,K):
    p=0*u; b=0.; aa=[]; bb=[]
    for _ in range(K+1):
        h=M@u
        a=h@u; v=h-a*u-b*p
        coef=np.linalg.norm(v)
        aa.append(a); bb.append(coef**2)
        p,u,b=u,v/coef,coef
    return np.array(aa[1:]),np.array(bb[1:])


def main():
    v=.6557340482382443
    K=12
    for q in (.001,.0005,.00025):
        M,U=compressed(q,v,K)
        a,b=scalar(M,U[:,0],K)
        Mneg,Un=compressed(-q,v,K)
        assert np.max(abs(scalar(Mneg,Un[:,0],K)[0]-a))<1e-13
        err=max(np.max(abs(a/q**2-v*v)),np.max(abs((b-1)/q**2-v*v)))
        print('q',q,'max error over',K,'tail levels for both observables:',err)
        assert err<.001
        assert np.max(abs(a/q**2-2*v*v))>.40
    M,U=compressed(0,v,K,.024)
    a,b=scalar(M,U[:,1],K)
    assert max(np.max(abs(a-.024)),np.max(abs(b-1)))<1e-13
    print('independent branch under common diagonal tilt',a[-1],b[-1])
if __name__=='__main__':main()
