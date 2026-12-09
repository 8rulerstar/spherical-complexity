# Exact finite-N covariance of x=(block sums of fields at x and x', energies)/N, versus the limit Gamma(q) in pair.py.
# Each statistic is linear in the couplings J, so N*Cov = N * W W^T exactly.  [exact finite-N linear algebra; numerical]
import numpy as np, itertools, pair
import math
def exact_cov(N,m,c,p):
    eps=np.array([1.0]*m+[-1.0]*(N-m)); blocks=[np.arange(m),np.arange(m,N)]
    out=np.zeros((6,6))
    for k,beta2 in ((2,c),(p,math.factorial(p)*(1-c)/2)):
        I=np.array(list(itertools.combinations(range(N),k))); amp=np.sqrt(beta2)*N**(-(k-1)/2)
        sgn=np.prod(eps[I],axis=1)
        # field at x=1: h_i = sum_{I∋i} amp J_I ; at x'=eps: h'_i = sum_{I∋i} amp J_I eps_I
        cnt=[np.isin(I,b).sum(axis=1) for b in blocks]       # |I ∩ block|
        W=np.zeros((6,len(I)))
        W[0]=amp*cnt[0]; W[1]=amp*cnt[1]; W[2]=amp*sgn*cnt[0]; W[3]=amp*sgn*cnt[1]
        W[4]=amp*np.ones(len(I)); W[5]=amp*sgn
        out+=W@W.T
    return out/N   # N*Cov(S/N) = WW^T/N
np.set_printoptions(precision=4,suppress=True)
c,p=0.7,3
for N in (24,48,96):
    m=3*N//4; q=(2*m-N)/N
    E=exact_cov(N,m,c,p); G=pair.Gamma(q,c,p)
    print(f"N={N} q={q} max|N Cov - Gamma| = {np.abs(E-G).max():.4e}  (x N = {N*np.abs(E-G).max():.3f})")
c,p=0.5,4
for N in (24,48):
    m=N//4; q=(2*m-N)/N; E=exact_cov(N,m,c,p); G=pair.Gamma(q,c,p)
    print(f"p=4 N={N} q={q} max|N Cov - Gamma| = {np.abs(E-G).max():.4e}  (x N = {N*np.abs(E-G).max():.3f})")
