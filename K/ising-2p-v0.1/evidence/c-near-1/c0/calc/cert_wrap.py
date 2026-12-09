# Wrapper: run ../../../certify-even/calc/cert_near.py or cert_far.py at another (c,p) WITHOUT editing them.
# How: import certify-even's model.py, overwrite its module constants C,P (and the derived A,BB,S0, which model.py computes
# at import from C,P; all model functions read these globals at call time), then exec the cert script's source with the
# literal (c,p)=(0.9,4) occurrences replaced. Each replacement is counted and asserted, so a silent miss aborts the run.
# usage: cert_wrap.py near C P  TAU_LO TW QN          (same args as cert_near.py after C P)
#        cert_wrap.py far  C P  E_LO E_HI NS QA tag   (same args as cert_far.py after C P)
# C is passed as a decimal string; the interval const(C) encloses it.
import os,sys
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
CE=__import__('os').path.normpath(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)), '../../..'))+'/certify-even/calc'
sys.path.insert(0,CE); sys.path.insert(0,CE+'/../../second-moment/calc'); sys.path.insert(0,CE+'/../../annealed/calc')
mode,cs,P=sys.argv[1],sys.argv[2],int(sys.argv[3]); cf=float(cs)
assert P%2==0 and P>=4, "cert code relies on U even in q (p even)"
import iv, model
from iv import const
model.C=const(cs); model.P=P
model.A=model.C+(1.0-model.C)*(P/2.0); model.BB=model.C+(1.0-model.C)*(P*(P-1)/2.0); model.S0=iv.sqrt(model.A)
print(f"# cert_wrap: mode={mode} c={cs} p={P}; model.C=[{model.C.lo!r},{model.C.hi!r}] model.A=[{model.A.lo!r},{model.A.hi!r}]",flush=True)
if mode=="near":
    path=CE+'/cert_near.py'; src=open(path).read()
    reps=[(",0.9,4",f",{cf!r},{P}",4),("c=0.9 p=4",f"c={cs} p={P}",1)]
elif mode=="far":
    path=CE+'/cert_far.py'; src=open(path).read()
    xi1=cf+(1-cf)*P/2
    reps=[("c,p=0.9,4",f"c,p={cf!r},{P}",1),("SQ=np.sqrt(1.1)",f"SQ=np.sqrt({xi1!r})",1),("c=0.9 p=4",f"c={cs} p={P}",1)]
else: raise SystemExit("mode near|far")
for a,b,n in reps:
    k=src.count(a); assert k==n,(a,k,n); src=src.replace(a,b)
sys.argv=[path]+sys.argv[4:]
exec(compile(src,path,'exec'),{'__name__':'__main__','__file__':path})
