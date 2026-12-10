# Zero-temperature 1-flip dynamics on Ising 2+p mixtures (local MAXIMA of H, convention of annealed/PROOF.md sec.1).
# H = H_2 + H_p, xi(q) = c q^2/2 + (1-c) q^p/2, e = H/N, h_i = x_i d_i H, flip i changes H by -2 h_i.
# 2-body part: exact dense SK, H_2 = sqrt(c) sum_{i<j} A_ij x_i x_j, A_ij ~ N(0,1/N).
# p-body part, one of
#   'dense'  : exact model, all C(N,p) couplings (p=3,4 only, small N), beta_p^2 = p!(1-c)/2, scale N^{-(p-1)/2}
#   'sparse' : DILUTED approximation: M = d N / p random p-sets, weights N(0, N(1-c)/(2M)); Var H_p = N(1-c)/2 and
#              Var h_i^(p) ~ p(1-c)/2 = xi_p'(1) as in the dense model; per-spin degree d. Not the dense model; d-scan checks it.
# Modes: 0 greedy (most negative h), 1 random improving flip, 2 zero-T Glauber (random sequential, accept iff h_i<0),
#        3 reluctant (least negative h).  Mode 1 and 2 have the same embedded jump chain (same endpoint law).
# Output: one TSV line per run, flushed.
import os
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMBA_NUM_THREADS","VECLIB_MAXIMUM_THREADS"):
    os.environ[k]="1"
import sys, time, math
import numpy as np
from numba import njit

@njit(cache=True)
def seed(s): np.random.seed(s)

@njit(cache=True)
def gen_A(N):
    A=np.zeros((N,N)); sc=1.0/math.sqrt(N)
    for i in range(N):
        for j in range(i+1,N):
            g=np.random.normal()*sc; A[i,j]=g; A[j,i]=g
    return A

@njit(cache=True)
def gen_sparse(N,p,M):
    E=np.empty((M,p),np.int64)
    for m in range(M):
        k=0
        while k<p:
            v=np.random.randint(N); ok=True
            for t in range(k):
                if E[m,t]==v: ok=False
            if ok:
                E[m,k]=v; k+=1
    deg=np.zeros(N,np.int64)
    for m in range(M):
        for t in range(p): deg[E[m,t]]+=1
    ptr=np.zeros(N+1,np.int64)
    for i in range(N): ptr[i+1]=ptr[i]+deg[i]
    inc=np.empty(ptr[N],np.int64); fill=ptr[:-1].copy()
    for m in range(M):
        for t in range(p):
            i=E[m,t]; inc[fill[i]]=m; fill[i]+=1
    return E,ptr,inc

@njit(cache=True)
def gen_dense3(N):
    T=np.zeros((N,N,N),np.float32)
    for i in range(N):
        for j in range(i+1,N):
            for k in range(j+1,N):
                g=np.float32(np.random.normal())
                T[i,j,k]=g;T[i,k,j]=g;T[j,i,k]=g;T[j,k,i]=g;T[k,i,j]=g;T[k,j,i]=g
    return T

@njit(cache=True)
def gen_dense4(N):
    T=np.zeros((N,N,N,N),np.float32)
    for i in range(N):
        for j in range(i+1,N):
            for k in range(j+1,N):
                for l in range(k+1,N):
                    g=np.float32(np.random.normal()); a=(i,j,k,l)
                    for p0 in range(4):
                        for p1 in range(4):
                            if p1==p0: continue
                            for p2 in range(4):
                                if p2==p0 or p2==p1: continue
                                p3=6-p0-p1-p2
                                T[a[p0],a[p1],a[p2],a[p3]]=g
    return T

# ---------- fields ----------
@njit(cache=True)
def h2_init(A,x,sc):
    N=x.shape[0]; f=A@x; return sc*x*f, f   # f = A x
@njit(cache=True)
def hp_sparse_init(x,E,w,ptr,inc):
    N=x.shape[0]; M=E.shape[0]; m=np.empty(M)
    for e in range(M):
        v=w[e]
        for t in range(E.shape[1]): v*=x[E[e,t]]
        m[e]=v
    hp=np.zeros(N)
    for e in range(M):
        for t in range(E.shape[1]): hp[E[e,t]]+=m[e]
    return hp,m
@njit(cache=True)
def G3_init(T,x):
    N=x.shape[0]; G=np.zeros(N)
    for i in range(N):
        s=0.0
        for j in range(N):
            if x[j]==0: continue
            t=0.0
            for k in range(N): t+=T[i,j,k]*x[k]
            s+=x[j]*t
        G[i]=s
    return G
@njit(cache=True)
def G4_init(T,x):
    N=x.shape[0]; G=np.zeros(N)
    for i in range(N):
        s=0.0
        for j in range(N):
            for k in range(N):
                t=0.0
                for l in range(N): t+=T[i,j,k,l]*x[l]
                s+=x[j]*x[k]*t
        G[i]=s
    return G

# ---------- generic driver: kind 0 sparse, 1 dense3, 2 dense4 ----------
@njit(cache=True)
def run(mode,kind,x,A,sc2,E,w,ptr,inc,T3,T4,scp,maxflips):
    N=x.shape[0]; p=E.shape[1] if kind==0 else (3 if kind==1 else 4)
    h2,f=h2_init(A,x,sc2)
    if kind==0:
        hp,m=hp_sparse_init(x,E,w,ptr,inc); G=np.zeros(1)
    elif kind==1:
        G=G3_init(T3,x); hp=scp*x*G; m=np.zeros(1)
    else:
        G=G4_init(T4,x); hp=scp*x*G; m=np.zeros(1)
    h=h2+hp
    nflip=0; picks=0
    while nflip<maxflips:
        # choose
        l=-1
        if mode==0:
            best=0.0
            for i in range(N):
                if h[i]<best: best=h[i]; l=i
        elif mode==3:
            best=-1e300
            for i in range(N):
                if h[i]<0.0 and h[i]>best: best=h[i]; l=i
        elif mode==1:
            cnt=0
            for i in range(N):
                if h[i]<0.0: cnt+=1
            if cnt>0:
                r=np.random.randint(cnt)
                for i in range(N):
                    if h[i]<0.0:
                        if r==0: l=i; break
                        r-=1
        else:
            cnt=0
            for i in range(N):
                if h[i]<0.0: cnt+=1
            if cnt>0:
                while True:
                    i=np.random.randint(N); picks+=1
                    if h[i]<0.0: l=i; break
        if l<0: break
        # flip l
        xl=x[l]
        for k in range(N): f[k]-=2.0*A[l,k]*xl   # row access (A symmetric), cache friendly
        x[l]=-xl
        for k in range(N): h2[k]=sc2*x[k]*f[k]
        if kind==0:
            for q in range(ptr[l],ptr[l+1]):
                e=inc[q]; old=m[e]; m[e]=-old
                for t in range(p): hp[E[e,t]]-=2.0*old
        elif kind==1:
            for i in range(N):
                if i==l: continue
                t=0.0
                for k in range(N): t+=T3[i,l,k]*x[k]
                # t uses new x but T[i,l,l]=0 so x_l irrelevant
                G[i]-=4.0*xl*t
            for i in range(N): hp[i]=scp*x[i]*G[i]
        else:
            for i in range(N):
                if i==l: continue
                s=0.0
                for k in range(N):
                    if k==l: continue
                    t=0.0
                    for q in range(N): t+=T4[i,l,k,q]*x[q]
                    s+=x[k]*t
                G[i]-=6.0*xl*s
            for i in range(N): hp[i]=scp*x[i]*G[i]
        for k in range(N): h[k]=h2[k]+hp[k]
        nflip+=1
    return nflip,picks

def fields_exact(kind,x,A,sc2,E,w,ptr,inc,T3,T4,scp):
    h2,_=h2_init(A,x,sc2)
    if kind==0: hp,_=hp_sparse_init(x,E,w,ptr,inc)
    elif kind==1: hp=scp*x*G3_init(T3,x)
    else: hp=scp*x*G4_init(T4,x)
    return h2,hp

MODES={'greedy':0,'random':1,'glauber':2,'reluctant':3}
def main():
    # usage: sim.py tag c p kind(sparse|dense|none) d N nsamp nstart modes seed0
    tag,c,p,kind,d,N,nsamp,nstart,modes,seed0=sys.argv[1:11]
    c=float(c);p=int(p);d=float(d);N=int(N);nsamp=int(nsamp);nstart=int(nstart);seed0=int(seed0)
    modes=[MODES[s] for s in modes.split(',')]
    sc2=math.sqrt(c)
    print(f"# tag={tag} c={c} p={p} kind={kind} d={d} N={N} nsamp={nsamp} nstart={nstart} modes={modes} seed0={seed0}",flush=True)
    print("#tag\tc\tp\tkind\td\tN\tsample\tstart\tmode\te\ty2\typ\tnflip\tminh\tfrac_h<0.05\tfrac_h<0.2\tmean_h\tybar\tVy\tsecs",flush=True)
    E=np.zeros((1,max(p,2)),np.int64); w=np.zeros(1); ptr=np.zeros(2,np.int64); inc=np.zeros(1,np.int64)
    T3=np.zeros((1,1,1),np.float32); T4=np.zeros((1,1,1,1),np.float32); scp=0.0; kc=0
    for s in range(nsamp):
        seed(seed0*100003+s); np.random.seed(seed0*100003+s)
        A=gen_A(N)
        if c<1.0 and kind=='sparse':
            kc=0; M=int(round(d*N/p)); E,ptr,inc=gen_sparse(N,p,M)
            w=np.random.normal(size=M)*math.sqrt(N*(1-c)/(2*M))
        elif c<1.0 and kind=='dense':
            beta=math.sqrt(math.factorial(p)*(1-c)/2)
            if p==3: kc=1; T3=gen_dense3(N); scp=beta/N/2.0
            elif p==4: kc=2; T4=gen_dense4(N); scp=beta/N**1.5/6.0
            else: raise SystemExit("dense only p=3,4")
        else:
            kc=0; M=0; E=np.zeros((0,max(p,2)),np.int64); w=np.zeros(0); ptr=np.zeros(N+1,np.int64); inc=np.zeros(0,np.int64)
        for st in range(nstart):
            x0=np.where(np.random.random(N)<0.5,-1.0,1.0)
            for mo in modes:
                x=x0.copy(); t0=time.time()
                nf,_=run(mo,kc,x,A,sc2,E,w,ptr,inc,T3,T4,scp,50*N*N)
                h2,hp=fields_exact(kc,x,A,sc2,E,w,ptr,inc,T3,T4,scp)
                h=h2+hp; pp=p if c<1 else 2
                y2=h2.sum()/2/N; yp=(hp.sum()/pp/N) if c<1 else 0.0
                y=x*(A@x)
                print(f"{tag}\t{c}\t{p}\t{kind}\t{d}\t{N}\t{s}\t{st}\t{mo}\t{y2+yp:.6f}\t{y2:.6f}\t{yp:.6f}\t{nf}\t{h.min():.3e}\t{(h<0.05).mean():.5f}\t{(h<0.2).mean():.5f}\t{h.mean():.5f}\t{y.mean():.5f}\t{y.var():.5f}\t{time.time()-t0:.2f}",flush=True)
if __name__=="__main__": main()
