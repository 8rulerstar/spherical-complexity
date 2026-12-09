# (i) triangle form check: Phi3(q,q,2q) - Psi(q)*2 - Psi(2q) + 3Sigma ?= 2 W q^3 (odd part)  [numerical]
# (ii) bisection of c where m*=1 for p=3 (Landau boundary continuous/discontinuous)       [numerical]
import sys, numpy as np, rep, pair, msweep
c,p=0.9,3; Et=0.6813437318; S=pair.Sigma(Et,c,p)
def nonpair(q12,q13,q23):
    v=rep.Phi(np.array([[1,q12,q13],[q12,1,q23],[q13,q23,1]]),Et,c,p)[0]
    return v-sum(pair.Psi(q,Et,c,p)[0] for q in (q12,q13,q23))+3*S
for h in (0.01,0.02):
    odd=(nonpair(h,h,2*h)-nonpair(-h,-h,-2*h))/2
    print(f"h={h}: odd nonpair(q,q,2q)/(2 q^3) = {odd/(2*h**3):.6f}  (W=0.386030)",flush=True)
lo,hi=0.6,0.7
for _ in range(7):
    mid=(lo+hi)/2; m=msweep.run(mid,3)[3]
    print(f"c={mid:.5f} m*={m:.5f}",flush=True)
    if m>1: lo=mid
    else: hi=mid
print(f"# m*=1 at c in [{lo:.5f},{hi:.5f}] (p=3)")
