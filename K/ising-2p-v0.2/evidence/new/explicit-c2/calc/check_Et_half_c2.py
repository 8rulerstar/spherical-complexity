# [explicit-c2] adapted copy of check_Et_half.py: p and c-range as arguments.
# usage: python check_Et_half_c2.py P C_LO C_HI N   (N equal dyadic c-boxes)
# For every c-box there is a point tau with e(tau;c).lo >= 1/2 and D(tau;c).hi < 0 for all c in the box => E_t(c) > 1/2.
import os
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
import sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np, modelc as M
from iv import IV
from fractions import Fraction as F
P=int(sys.argv[1]); a=F(sys.argv[2]); b=F(sys.argv[3]); n=int(sys.argv[4]); M.P=P
cl=np.array([float(a+(b-a)*i/n) for i in range(n)]); ch=np.array([float(a+(b-a)*(i+1)/n) for i in range(n)])
assert all(F(x)==a+(b-a)*i/n for i,x in enumerate(cl)) and all(F(x)==a+(b-a)*(i+1)/n for i,x in enumerate(ch))
M.set_c(IV(cl,ch))
lo=np.full(n,-3.0); hi=np.full(n,4.0)
for _ in range(60):
    m=0.5*(lo+hi); ok=M.tau_quantities(IV(m))['e'].lo>=0.5; hi=np.where(ok,m,hi); lo=np.where(ok,lo,m)
d=M.tau_quantities(IV(hi))
print(f"p={P} c=[{a},{b}] {n} boxes: all e.lo>=1/2:",bool(np.all(d['e'].lo>=0.5)),"max D.hi:",float(np.max(d['D'].hi)),"all D.hi<0:",bool(np.all(d['D'].hi<0)))
