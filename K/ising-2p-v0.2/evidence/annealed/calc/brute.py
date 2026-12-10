# (iv) Brute-force enumeration of E[# local maxima with H/N in energy bins], Ising 2+p mixture, p=3.
# Independent of the derivation: builds J_I explicitly, enumerates all 2^N configurations, checks all 1-flip
# energy changes directly (H(x^{(i)})-H(x) <= 0), averages over disorder samples.
# Also: Monte Carlo of the Lemma 1 representation  E X_N(I) = 2^N P( r + sqrt(a_N)(g-gbar) >= 0, e in I ).
# usage: python brute.py c N nsamp seed
import os
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
import sys, itertools, math, numpy as np
from math import comb, factorial
c=float(sys.argv[1]); N=int(sys.argv[2]); S=int(sys.argv[3]); seed=int(sys.argv[4]); p=3
rng=np.random.default_rng(seed)
b2=math.sqrt(c); b3=math.sqrt(factorial(p)*(1-c)/2)
X=1-2*((np.arange(2**N)[:,None]>>np.arange(N))&1).astype(np.int8)   # all configs, rows
Xf=X.astype(np.float64)
trip=np.array(list(itertools.combinations(range(N),3)))
pairs=np.array(list(itertools.combinations(range(N),2)))
edges=np.linspace(-1.0,1.5,26)   # e bins width 0.1
cnt=np.zeros(len(edges)-1); cnt2=np.zeros(len(edges)-1); tot=0.0
P2=Xf[:,pairs[:,0]]*Xf[:,pairs[:,1]]; P3=Xf[:,trip[:,0]]*Xf[:,trip[:,1]]*Xf[:,trip[:,2]]  # monomials
for smp in range(S):
    g=rng.standard_normal(len(pairs)); J=rng.standard_normal(len(trip))
    # energy of every config, direct sum over monomials
    H2=P2@g*b2/math.sqrt(N)
    H3=P3@J*b3/N
    H=H2+H3
    # 1-flip neighbours: index of x^{(i)} is idx ^ (1<<i)
    idx=np.arange(2**N); stable=np.ones(2**N,bool)
    for i in range(N): stable&= H[idx^(1<<i)]-H<=1e-12
    e=H[stable]/N; hcount,_=np.histogram(e,edges); cnt+=hcount; cnt2+=hcount**2; tot+=stable.sum()
cnt/=S; sd=np.sqrt(np.maximum(cnt2/S-cnt**2,0)/S)
# Lemma 1 representation MC (exact finite-N variances)
aN=b2**2*comb(N-2,1)/N + b3**2*comb(N-2,2)/N**2
v2=b2**2*comb(N,2)/N**2; v3=b3**2*comb(N,3)/N**3     # Var(H_k)/N = v_k  -> Var(H_k/N)=v_k/N
M=4_000_000; mc=np.zeros(len(edges)-1); done=0
while done<M:
    m=200_000; y2=rng.standard_normal(m)*math.sqrt(v2/N); y3=rng.standard_normal(m)*math.sqrt(v3/N)
    gg=rng.standard_normal((m,N)); Y=gg-gg.mean(1,keepdims=True)
    r=2*y2+3*y3; ok=(r[:,None]+math.sqrt(aN)*Y>=0).all(1)
    hc,_=np.histogram((y2+y3)[ok],edges); mc+=hc; done+=m
mc=mc/M*2**N
print(f"# c={c} p={p} N={N} samples={S} seed={seed} mean_total={tot/S:.4f}")
print("# bin_lo bin_hi  E[#]_brute  sd  E[#]_lemma1_MC  (1/N)log brute")
for k in range(len(edges)-1):
    if cnt[k]>0 or mc[k]>0:
        print(f"{edges[k]:+.2f} {edges[k+1]:+.2f} {cnt[k]:.5f} {sd[k]:.5f} {mc[k]:.5f} {np.log(cnt[k])/N if cnt[k]>0 else float('nan'):.5f}")
