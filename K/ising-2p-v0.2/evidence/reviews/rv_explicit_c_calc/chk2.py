# Interval check (using the repo's iv/modelc): for every c-box of width 1/128 in [9/16,1] there is a point tau with
# e(tau;c).lo >= 1/2 and D(tau;c).hi < 0 for all c in the box  =>  E_t(c) > 1/2 (given D increasing, e increasing).
import os
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
import sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'../../explicit-c/calc'))
import numpy as np, modelc as M
from iv import IV
from fractions import Fraction as F
n=56; cl=np.array([float(F(9,16)+F(i,128)) for i in range(n)]); ch=np.array([float(F(9,16)+F(i+1,128)) for i in range(n)])
assert ch[-1]==1.0
M.set_c(IV(cl,ch))
lo=np.full(n,-3.0); hi=np.full(n,4.0)
for _ in range(60):
    m=0.5*(lo+hi); ok=M.tau_quantities(IV(m))['e'].lo>=0.5; hi=np.where(ok,m,hi); lo=np.where(ok,lo,m)
d=M.tau_quantities(IV(hi))
print("all e.lo>=1/2:",bool(np.all(d['e'].lo>=0.5)),"max D.hi:",float(np.max(d['D'].hi)),"all D.hi<0:",bool(np.all(d['D'].hi<0)))
