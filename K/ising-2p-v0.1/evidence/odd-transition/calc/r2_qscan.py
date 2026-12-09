# For each q with Psi(q)-2Sigma>0 (R1), compute max_{q'} D3(q,q') (R2 needs <=0).  [수치만]
# usage: r2_qscan.py c p e qlo qhi dq [dq']
import os
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
import sys, time, numpy as np
HERE=os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0,os.path.join(HERE,'../../odd-p/calc')); sys.path.insert(0,os.path.join(HERE,'../../second-moment/calc'))
import pair, rep
c,p,e=float(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3])
qlo,qhi,dq=map(float,sys.argv[4:7]); dqq=float(sys.argv[7]) if len(sys.argv)>7 else 0.01
S=pair.Sigma(e,c,p); t0=time.time()
print(f"# c={c} p={p} e={e} Sigma={S:.10f}  cols: q Psi-2Sigma maxD3 argq' q^2 D3(q'=q) maxresid",flush=True)
M=lambda a,d: np.array([[1,a,a],[a,1,d],[a,d,1]])
for q in np.arange(qlo,qhi+1e-12,dq):
    P,_,nq=pair.Psi(q,e,c,p); tgt=2*P-S
    grid=np.arange(2*q-1+dqq,1-dqq/2,dqq); start=int(np.argmin(abs(grid-q)))
    vals={}; mr=nq
    for rng in (range(start,len(grid)),range(start-1,-1,-1)):
        v=None if rng.start==start else vals[grid[start]][1]
        for j in rng:
            try: val,v,n=rep.Phi(M(q,grid[j]),e,c,p,v0=v)
            except Exception: v=None; continue
            vals[grid[j]]=(val-tgt,v); mr=max(mr,n)
    ks=sorted(vals); d=np.array([vals[k][0] for k in ks]); i=int(np.argmax(d))
    dqq_q=rep.Phi(M(q,q),e,c,p)[0]-tgt
    print(f"{q:.4f} {P-2*S:+.4e} {d[i]:+.4e} {ks[i]:+.3f} {q*q:.3f} {dqq_q:+.4e} {mr:.0e} ({time.time()-t0:.0f}s)",flush=True)
