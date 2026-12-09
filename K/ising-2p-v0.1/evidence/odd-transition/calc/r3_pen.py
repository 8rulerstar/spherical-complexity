# Separation penalty for r3_local: Psi(q;e,e) - Sigma(e) for q near 1 (pair exponent, ../../second-moment/calc/pair.py, read-only).
import os,sys
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(HERE,'../../second-moment/calc'))
import pair
c,p,e=float(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3])
S=pair.Sigma(e,c,p); print(f"# c={c} p={p} e={e} Sigma={S:.8f}; columns q, Psi-Sigma, resid",flush=True)
v=None
for q in [0.5,0.6,0.7,0.8,0.85,0.9,0.92,0.94,0.96,0.97,0.98,0.99,0.995,0.998]:
    try:
        P,v,n=pair.Psi(q,e,c,p,v0=v)
        print(f"{q:.4f} {P-S:+.6e} {n:.1e}",flush=True)
    except Exception as ex:
        print(f"{q:.4f} FAIL {ex}",flush=True); v=None
