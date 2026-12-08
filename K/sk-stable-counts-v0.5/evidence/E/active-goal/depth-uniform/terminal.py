"""Independent finite matrices for the terminal monic coefficient and Gram dual."""
import numpy as np


def polynomials(A,w,n):
    cols=[w,A@w]
    for i in range(2,n+1): cols.append(A@cols[-1]-cols[-2])
    return np.column_stack(cols[:-1]),cols[-1]


def test_general():
    rng=np.random.default_rng(194)
    for complex_case in (False,True):
        X=rng.normal(size=(13,13))
        if complex_case:X=X+1j*rng.normal(size=(13,13))
        A=.17*(X+X.T)
        w=rng.normal(size=13);w/=np.linalg.norm(w)
        n=5
        B,f=polynomials(A,w,n)
        dual=B@np.linalg.solve(B.T@B,np.eye(n)[:,-1])
        projection=B@np.linalg.solve(B.T@B,B.T)
        trace=np.trace(projection@A)
        assert abs(dual.T@f-trace)<1e-10
        print('arbitrary complex symmetric' if complex_case else 'arbitrary real symmetric',
              'trace and terminal dual agreement',abs(dual.T@f-trace))
        assert abs(dual.T@f+trace)>1e-3


def cases(n,amp):
    v=.65
    G=np.zeros((2*n+2,2*n+2))
    for start in (0,n+1):
        G[start,start]=2-v
        for j in range(n):
            G[start+j,start+j+1]=G[start+j+1,start+j]=np.sqrt(v) if j==0 else 1
    G[0,:]=0;G[:,0]=0
    start=np.zeros(len(G),complex);start[1]=1
    end=np.zeros(len(G));end[n]=1
    B0,f0=polynomials(G,start,n)
    assert np.max(abs(f0))==0 and np.max(abs(B0[:,-1]-end))==0
    rng=np.random.default_rng(184+n)
    ix=[0,1,n+1,n+2]
    p=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4));p+=p.T.copy()
    E=np.zeros_like(G,dtype=complex)
    E[np.ix_(ix,ix)]=p*.02*amp/n/np.linalg.norm(p,'fro')
    H=np.zeros_like(E)
    for j in range(1,n+1):
        for r,s in [(j,j),(j,j+n+1),(j+n+1,j+n+1)]+([(j,j+1),(j+n+1,j+n+2),(j,j+n+2)] if j<n else []):
            H[r,s]=H[s,r]=rng.normal()+1j*rng.normal()
    H*=.02*amp/n**1.5/np.linalg.norm(H,'fro')
    init=start.copy();init[n+1]+=.005j*amp/n
    A=G+E+H
    B,f=polynomials(A,init,n); coeff=np.eye(n)[:,-1]
    assert np.max(abs(end@B[:,:-1]))<1e-16
    dual=B@np.linalg.solve(B.T@B,coeff)
    proj=B@np.linalg.solve(B.T@B,B.T)
    trace=np.trace(proj@A)
    assert abs(trace-dual.T@f)<1e-10
    print('N',n,'amplitude',amp,'scaled norms f, dual-e, terminal coordinate, sum',
          np.sqrt(n)*np.linalg.norm(f),np.sqrt(n)*np.linalg.norm(dual-end),
          n*abs(end@f), n*abs(trace))
    return np.linalg.norm(B.T@B-np.eye(n),2)<1/16

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    test_general()
    for n in (8,16,32,64,96): assert cases(n,1)
    assert not cases(16,80)
    print('amplified perturbation fails the unchanged Gram criterion')
