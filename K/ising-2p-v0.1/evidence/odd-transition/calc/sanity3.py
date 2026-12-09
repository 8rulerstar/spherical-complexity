# sanity checks of rep.Phi (n=3) used in r2_scan.py  [수치만]
import os
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS"): os.environ[k]="1"
import sys, numpy as np
HERE=os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0,os.path.join(HERE,'../../odd-p/calc')); sys.path.insert(0,os.path.join(HERE,'../../second-moment/calc'))
import pair, rep
c,p,e=0.5,3,0.76; S=pair.Sigma(e,c,p)
M=lambda a,b,d: np.array([[1,a,b],[a,1,d],[b,d,1]])
print("Phi3(0,0,0)-3Sigma =", rep.Phi(M(0,0,0),e,c,p)[0]-3*S)
q,qq=0.539350,0.5287
v1=rep.Phi(M(q,q,qq),e,c,p)[0]; v2=rep.Phi(M(q,qq,q),e,c,p)[0]; v3=rep.Phi(M(qq,q,q),e,c,p)[0]
print("permutation invariance:", v1, v2, v3)
# n=2 vs pair
print("rep n=2 vs pair.Psi:", rep.Phi(np.array([[1,q],[q,1]]),e,c,p)[0], pair.Psi(q,e,c,p)[0])
# product check: Phi3(q,0,0)?? x,y overlap q, z orthogonal to both: expect Psi(q)+Sigma only if independent (not exact)
print("Phi3(q,0,0) - Psi(q) - Sigma =", rep.Phi(M(q,0,0),e,c,p)[0]-pair.Psi(q,e,c,p)[0]-S)
