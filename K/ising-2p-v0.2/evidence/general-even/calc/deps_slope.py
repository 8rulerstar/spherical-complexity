# [numerical only] first-order sensitivity of the middle-overlap pair margin in eps=1-c, 2+p mixture, at e=e_c (SK D=0 point).
# Delta_c(q,e)=Psi_c(q;e,e)-2Sigma_c(e). Uses c=1-h, 1-2h (pair.py is not valid at c=1); linear extrapolation gives
# Delta_1 and slope dDelta/deps. eps_mid(p,q) := -Delta_1/slope (if slope>0) is the first-order eps at which the margin closes.
# Reads ../../second-moment/calc/pair.py (read-only). Usage: deps_slope.py p1,p2,.. q1,q2,.. h
import os,sys
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
R=__import__('os').path.normpath(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)), '../..'))
sys.path.insert(0,R+'/second-moment/calc')
import pair
EC=0.6721329760
def delta(q,e,c,p):
    v=None; P=None
    # continuation from q=0 in steps, as pair.scan_q does
    n=max(2,int(abs(q)/0.02)); 
    for j in range(1,n+1):
        P,v,_=pair.Psi(q*j/n,e,c,p,v0=v)
    return P-2*pair.Sigma(e,c,p)
if __name__=="__main__":
    ps=[int(x) for x in sys.argv[1].split(',')]; qs=[float(x) for x in sys.argv[2].split(',')]; h=float(sys.argv[3])
    for p in ps:
        for q in qs:
            d1=delta(q,EC,1-h,p); d2=delta(q,EC,1-2*h,p)
            slope=(d1-d2)/h; D1=d1+h*(d1-d2)/h*1.0  # linear extrapolation to eps=0: D(0)=2 d(h)-d(2h)
            D1=2*d1-d2
            em=(-D1/slope) if slope>0 else float('inf')
            print(f"p={p} q={q} e=e_c Delta(1-h)={d1:+.6e} Delta(1-2h)={d2:+.6e} Delta_1~{D1:+.6e} dDelta/deps~{slope:+.5f} eps_mid~{em:.4g}",flush=True)
