"""[수치만] Euclidean realization of the two-chain deterministic GOE reveal."""
import numpy as np

def propagate(m,beta,q,depth):
    dimension=2*depth+6
    initial=np.array([[1,0,q,beta*q],[0,1,beta*q,beta**2*q],[q,beta*q,1,0],[beta*q,beta**2*q,0,1]])
    vec=np.zeros((dimension,4));vec[:4,:]=np.linalg.cholesky(initial).T
    v=[[vec[:,0],vec[:,1]],[vec[:,2],vec[:,3]]]
    image=[[m*w[0]+beta*w[1]] for w in v]
    max_cross=0.
    max_diagonal=0.
    max_radial=0.
    for j in range(1,depth+1):
        past=np.stack(v[0][:-1]+v[1][:-1],axis=1)
        mapped=np.stack(image[0]+image[1],axis=1)
        z=np.stack([v[0][-1],v[1][-1]],axis=1)
        ap=mapped@np.linalg.solve(past.T@past,past.T)
        p=past@np.linalg.solve(past.T@past,past.T)
        mean=ap+ap.T-p@ap
        y=mean@z;r=z-p@z
        y[2*j+2:2*j+4]+=np.linalg.cholesky(r.T@r).T
        diag=np.diag(z.T@y)
        for i in range(2):
            prev=float(image[i][-1]@v[i][-1])
            assert prev>0
            residual=y[:,i]-prev*v[i][-2]-diag[i]*z[:,i]
            norm2=residual@residual
            max_radial=max(max_radial,abs((norm2-1)/(q*q)-beta**4))
            v[i].append(residual/np.sqrt(norm2));image[i].append(y[:,i])
        left,right=[np.stack(row,axis=1) for row in v]
        assert np.max(np.abs(left.T@left-np.eye(len(v[0]))))<1e-12
        assert np.max(np.abs(right.T@right-np.eye(len(v[1]))))<1e-12
        t=np.array([1]+[beta]*(len(v[0])-1))
        max_cross=max(max_cross,np.max(abs(left.T@right/q-t[:,None]*t)))
        max_diagonal=max(max_diagonal,np.max(abs(diag/(q*q)-beta**4)))
    return max_cross,max_diagonal,max_radial

if __name__=='__main__':
    for beta in (.8,.75):
        m=2-beta*beta
        coarse=propagate(m,beta,.001,8)
        fine=propagate(m,beta,.0005,8)
        bad=propagate(m+.04,beta,.0005,8)
        assert max(fine)<.0005 and all(y < .27*x for x,y in zip(coarse,fine))
        assert min(bad)>.01
        print('beta',beta,'coarse errors',coarse,'fine errors',fine,'shifted m test FAIL errors',bad)
