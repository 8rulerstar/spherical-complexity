"""Finite complex symmetric, non-Hermitian tests of grouped Duhamel and both norms."""
import numpy as np


def norms(A):
    return np.linalg.norm(A, 2),np.linalg.norm(A, 'fro')


def chebyshev_columns(G,w,n):
    out=np.empty((len(G),n),dtype=complex)
    out[:,0]=w
    if n>1:
        out[:,1]=G@w
    for j in range(2,n):
        out[:,j]=G@out[:,j-1]-out[:,j-2]
    return out


def frame(n,seed,amplitude):
    rng=np.random.default_rng(seed)
    v=.6557340482382443
    A=np.zeros((2*n+2,2*n+2))
    # Site 0 in the tagged component has been compressed away.
    for base in (0,n+1):
        A[base,base]=2-v
        for i in range(n):
            A[base+i,base+i+1]=A[base+i+1,base+i]=np.sqrt(v) if i==0 else 1.
    A[0,:]=0
    A[:,0]=0
    d=rng.standard_normal((6,n))+1j*rng.standard_normal((6,n))
    delta=np.zeros_like(A,dtype=complex)
    for j in range(n):
        i=j+1
        delta[i,i],delta[n+1+i,n+1+i]=d[0,j],d[1,j]
        delta[i,n+1+i]=delta[n+1+i,i]=d[2,j]
        if j+1<n:
            delta[i,i+1]=delta[i+1,i]=d[3,j]
            delta[n+1+i,n+2+i]=delta[n+2+i,n+1+i]=d[4,j]
            delta[i,n+2+i]=delta[n+2+i,i]=d[5,j]
    delta*=amplitude/np.linalg.norm(delta,'fro')
    w=np.zeros(len(A));w[1]=1
    wprime=w.astype(complex)
    wprime[n+1]=.1j*amplitude
    return A,delta,w,wprime


def compute(n,power,amplitude,verbose=True):
    A,d,w,wprime=frame(n,100+n,amplitude/n**power)
    B0=chebyshev_columns(A,w,n)
    B=chebyshev_columns(A+d,wprime,n)
    err=B-B0
    lhs=chebyshev_columns(A,wprime-w,n)
    # Propagate the Duhamel sources as blocks; no subtraction among four matrices.
    for l in range(n-1):
        source=d@B[:,:n-l-1]
        t=source.copy()
        if l:
            t=A@source
        prev=source
        for j in range(2,l+1):
            t,prev=A@t-prev,t
        lhs[:,l+1:]+=t
    assert np.linalg.norm(lhs-err,'fro')<5e-12*n
    assert np.linalg.norm(d-d.conj().T,'fro')>.5*np.linalg.norm(d,'fro')
    Gram=B.T@B
    P=B@np.linalg.solve(Gram,B.T)
    P0=B0@B0.T
    diag_trace=np.trace(P@(A+d))
    trace_bound=(2*np.linalg.norm(A,2)*np.linalg.norm(P-P0,'fro')**2
                 +np.linalg.norm(P,'fro')*np.linalg.norm(d,'fro'))
    assert abs(diag_trace)<=trace_bound+1e-12
    en=norms(err)
    if verbose:
        print('N',n,'scale',power,'amplitude',amplitude,'basis operator/Frobenius',*en,
              'trace',abs(diag_trace),'trace bound',trace_bound)
    return np.linalg.norm(Gram-np.eye(n),2)<1/16


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    for n in (5,10,24,48):
        assert compute(n,2,.01)
        assert compute(n,1.5,.01)
    assert not compute(12,1.5,20)
    print('same 1/16 Gram tolerance at amplified complex perturbation FAIL')
