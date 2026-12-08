"""Reference kernel identities and joint perturbation checks on finite chains."""
from fractions import Fraction as F
from math import sqrt
import numpy as np


def full_chain(n,v):
    A=np.zeros((n+1,n+1))
    A[0,0]=2-v
    for i in range(n):
        A[i,i+1]=A[i+1,i]=sqrt(v) if i==0 else 1.
    return A


def one_kernel(n,v,i,j,l,alter=False):
    if i>j: i,j=j,i
    coeff=[F(0)]*(n+1)
    lag=j-i
    if lag>l: return 0.
    coef=1-v
    for s in range(0,2*(n-j)+1,2):
        b=l-lag-s
        if b<0: continue
        if i==0:
            # (1+x)/(1-(1-v)x)
            coeff[0]+=coef**b
            if b>=1: coeff[0]+=(-1 if alter else 1)*coef**(b-1)
        else:
            if b==0: coeff[0]+=1
            b-=2*i
            if b>=0:
                # shift times ((1-v)-x)/(1-(1-v)x)
                coeff[0]-=coef**(b+1)
                if b>=1: coeff[0]+=coef**(b-1)
    return float(coeff[0])*(sqrt(float(v)) if i==0 and j>0 else 1.)


def kernel_test(n,alter):
    v=F(16,25); A=full_chain(n,float(v))
    matrices=[np.eye(n+1),A]
    for _ in range(2,n+1):matrices.append(A@matrices[-1]-matrices[-2])
    max_error=0.
    for i in range(n+1):
        for j in range(n+1):
            for t in range(n+1):
                max_error=max(max_error,abs(one_kernel(n,v,i,j,t,alter)-matrices[t][i,j]))
    return max_error


def columns(G,w,n):
    A=np.empty((len(G),n),dtype=complex)
    A[:,0]=w
    A[:,1]=G@w
    for i in range(2,n): A[:,i]=G@A[:,i-1]-A[:,i-2]
    return A


def mixed_test(n,amp=1.):
    rng=np.random.default_rng(823+n)
    one=full_chain(n,.64)
    G0=np.zeros((2*n+2,2*n+2))
    G0[:n+1,:n+1]=one
    G0[n+1:,n+1:]=one
    G0[0,:]=0
    G0[:,0]=0
    I=[0,1,n+1,n+2]
    X=rng.standard_normal((4,4))+1j*rng.standard_normal((4,4))
    X+=X.T.copy()
    p=.014*amp/n
    X*=p/np.linalg.norm(X,'fro')
    E=np.zeros_like(G0,dtype=complex)
    E[np.ix_(I,I)]=X
    z=.014*amp/n**1.5
    H=np.zeros_like(E)
    for i in range(1,n+1):
        j=n+1+i
        for r,s in [(i,i),(j,j),(i,j)]+([(i,i+1),(j,j+1),(i,j+1)] if i<n else []):
            H[r,s]=H[s,r]=rng.standard_normal()+1j*rng.standard_normal()
    H*=z/np.linalg.norm(H,'fro')
    w=np.zeros(len(G0)); w[1]=1
    dw=np.zeros(len(G0),dtype=complex); dw[n+1]=.4j*p
    orig=columns(G0,w,n)
    bound=columns(G0+E,w+dw,n)
    final=columns(G0+E+H,w+dw,n)
    norm=lambda x:np.linalg.norm(x,'fro')
    gram=np.linalg.norm(final.T@final-np.eye(n),2)
    print('N',n,'amplitude',amp,'boundary and bulk HS changes',norm(bound-orig),
          norm(final-bound),'gram error',gram)
    return gram<1/16


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    for n in (4,7,12,20):
        err=kernel_test(n,False)
        print('kernel N',n,'all i,j and both terminal sites through time N, maximum error',err)
        assert err<1e-12
    bad=kernel_test(7,True)
    assert bad>.1
    print('kernel numerator with opposite sign FAIL',bad)
    for n in (8,16,32,64):
        assert mixed_test(n)
    assert not mixed_test(16,98)
    print('mixed Gram tolerance fails on amplified initial and bulk perturbation')
