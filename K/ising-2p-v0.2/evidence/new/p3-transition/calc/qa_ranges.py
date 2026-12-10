# Checks that each low_far.sh range starts at QA <= min cn3 prefix qA over all tau-boxes whose e-enclosure meets the range
# (logs/cn3_low_qA.npy from cn3.py -0.70 2e-3 0.3), for both signs, and that the ranges and cn3 boxes cover [0.2615,0.68].
import os,sys
PKG=os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)),'../../manuscript/ising-2p-v0.1/evidence/odd-p-trunc/calc/cont'))
sys.path.insert(0,PKG)
import numpy as np, m3
from m3 import model
from iv import IV
H=os.path.dirname(os.path.abspath(__file__))
a=np.load(os.path.join(H,'../logs/cn3_low_qA.npy')); e=model.tau_quantities(IV(a[0],a[1]))['e']
R=[(0.2615,0.27,0.039),(0.27,0.30,0.05),(0.30,0.35,0.105),(0.35,0.40,0.24),(0.40,0.65,0.26),(0.65,0.67,0.16),(0.67,0.675,0.10),(0.675,0.68,0.014)]
assert e.lo.min()<=0.2615 and all(R[i][1]==R[i+1][0] for i in range(len(R)-1)) and R[-1][1]==0.68
ok=True
for lo,hi,QA in R:
    m=(e.hi>=lo)&(e.lo<=hi); qn=a[2][m].min(); qp=a[3][m].min(); good=(QA<=qn) and (QA<=qp); ok&=good
    print(f"range [{lo},{hi}] boxes {m.sum()} min qA(-)={qn:.4f} min qA(+)={qp:.4f} QA={QA} ok={good}")
print(f"# RESULT all ranges joined: {ok}; cn3 boxes start at e={e.lo.min()!r}"); assert ok
