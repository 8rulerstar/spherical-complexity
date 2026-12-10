# p=3 view of ../../../certify-even/calc/model.py (read-only import; module constants re-set for (c,p)=(0.9,3), b=0).
# model.py formulas (Gamma, pair_upper, sigma_lower, tau_quantities, path_coeffs) take P from these globals.
import os,sys
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
R=__import__('os').path.normpath(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)), '../../..'))
for d in (R+'/certify-even/calc',R+'/second-moment/calc',R+'/annealed/calc',R+'/odd-p-trunc/calc'):
    if d not in sys.path: sys.path.insert(0,d)
import iv, model
model.P=3
model.A=model.C+(1.0-model.C)*(3/2.0)
model.BB=model.C+(1.0-model.C)*3.0
model.S0=iv.sqrt(model.A)
c,p=0.9,3
