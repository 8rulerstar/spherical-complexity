# RIGOR.md 10 (b): interval lower bound of k0 = 2 - ybar on the tau ranges of the kTM runs, and 4 tau_max < 1 with
# tau = (A0 q)^2/k0^2 <= 0.15^2/k0^2 (kTM.py asserts A0*Q <= 0.15).  usage: python3 k0_bound.py
import os,sys
for k_ in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k_]="1"
sys.path.insert(0,os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)),'../../manuscript/ising-2p-v0.1/evidence/odd-p-trunc/calc/cont')))
import numpy as np, m3, iv
from m3 import model
from iv import IV
print("# k0_bound: cmd python3 calc/k0_bound.py",flush=True)
# tau range: from 1.175 (below kTM start 1.1803427, KM:5) to 1.1805 (above the tau_t bracket end 1.180414582825006, KM:4); 1000 sub-boxes
ed=np.linspace(1.175,1.1805,1001); d=model.tau_quantities(IV(ed[:-1],ed[1:]))
k0lo=float((2.0-d['ybar']).lo.min()); ybhi=float(d['ybar'].hi.max())
t=IV(0.15)*IV(0.15)/(IV(k0lo)*IV(k0lo)); fourt=(t*4.0).hi
print(f"tau in [1.175,1.1805]: ybar <= {ybhi!r}, k0 = 2-ybar >= {k0lo!r}; tau_max <= 0.15^2/k0lo^2 = {t.hi!r}; 4 tau_max <= {fourt!r}; 4tau<1: {fourt<1}",flush=True)
assert k0lo>0.3 and fourt<1
print("# DONE")
