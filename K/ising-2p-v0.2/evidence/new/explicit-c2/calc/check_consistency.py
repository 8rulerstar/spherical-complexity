# Consistency checks [numerical only, not part of the certificate]:
#  (1) near path bound U (Taylor model, c a point) vs the float pair exponent Psi (pair.py): U(q)-Psi(q) >= 0, a2 = kappa D/2, a0 = 2 Sigma
#  (2) chord Sigma lower bound vs exact Sigma (tau_quantities) at the same e.
import os,sys
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
HERE=os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0,HERE); sys.path.insert(0,os.path.join(HERE,'../../second-moment/calc')); sys.path.insert(0,os.path.join(HERE,'../../annealed/calc'))
import numpy as np, iv, modelc as M, pair
from iv import IV
from tm import TM
PP=int(sys.argv[1]) if len(sys.argv)>1 else 4   # [explicit-c2] p argument
M.P=PP
CS=[float(x) for x in sys.argv[2].split(',')] if len(sys.argv)>2 else (0.6,0.75,0.9,0.99,0.999)
print('# p',PP)
for c in CS:
    M.set_c(IV(c))
    for t in (0.9,1.1):
        T=IV(np.array([t])); d,z0,z1,m0,m1,D1=M.path_coeffs(T); e=float(d['e'].mid()[0])
        q=TM.var(8,0.3125,(1,))
        zeta=[q*z1[i]+z0[i] for i in range(4)]; mu=[q*m1[i]+m0[i] for i in range(4)]
        U=M.pair_upper(q,d['e'],zeta,mu)
        a0=U.a[0]; a2=U.a[2]; S=d['Sig']
        gaps=[]
        for qq in (0.05,0.15,0.3):
            Uq=sum(float(U.a[k].mid()[0])*qq**k for k in range(9))
            Pq,_,nrm=pair.Psi(qq,e,c,PP); gaps.append(Uq-Pq)
        ch=M.sigma_lower_chord(IV(e),np.array(float(d['kq'].mid()[0])),np.array(t-1e-3),np.array(t+1e-3))
        print(f"c={c} tau={t} e={e:.6f} a0-2S={float(a0.mid()[0]-2*S.mid()[0]):+.1e} a2-kD/2={float(a2.mid()[0]-0.5*(d['kappa']*d['D']).mid()[0]):+.1e} "
              f"U-Psi(q=.05,.15,.3)={gaps[0]:+.2e},{gaps[1]:+.2e},{gaps[2]:+.2e} Sig-chord={float(S.mid()[0]-ch.mid()):+.2e}",flush=True)
