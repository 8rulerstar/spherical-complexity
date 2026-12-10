# Triangle coefficient W of the 3-replica annealed exponent and Landau 1RSB breakpoint m* = 3U/W.  [numerical only]
# f(q)=Phi3(q,q,q)-3Psi(q)+3Sigma = W q^3 + O(q^4);  chain g(q)=Phi3(q,q,0)-2Psi(q)+Sigma (expected O(q^4)).
import sys, numpy as np, rep, pair
c=float(sys.argv[1]); p=int(sys.argv[2]); e=float(sys.argv[3]) if len(sys.argv)>3 else None
sys.path.insert(0,'../../annealed/calc'); import core
from scipy.optimize import brentq
Et=brentq(lambda x: float(core.spectral(x,c,p)[2]),0.4,1.0,xtol=1e-13)
if e is None: e=Et
S=pair.Sigma(e,c,p); yb,Vy,D,Vg,_,_=core.spectral(e,c,p)
print(f"# c={c} p={p} e={e:.10f} E_t={Et:.10f} Sigma={S:.10f} D={D:+.3e} ybar={yb:.6f} Vy={Vy:.6f} Vg={Vg:.6f}")
def P2(q): return pair.Psi(q,e,c,p)[0]
def P3(q12,q13,q23): return rep.Phi(np.array([[1,q12,q13],[q12,1,q23],[q13,q23,1]]),e,c,p)
rows=[]
for q in (0.01,0.02,0.03,0.04,-0.01,-0.02,-0.03,-0.04):
    psi=P2(q); a,_,n1=P3(q,q,q); b,_,n2=P3(q,q,0)
    f=a-3*psi+3*S; g=b-2*psi+S
    rows.append((q,f,g)); print(f"q={q:+.3f} f/q^3={f/q**3:+.6f} g/q^3={g/q**3:+.3e} g/q^4={g/q**4:+.4f} resid={max(n1,n2):.1e}",flush=True)
r=dict((q,(f,g)) for q,f,g in rows)
for h in (0.01,0.02):
    odd=(r[h][0]-r[-h][0])/(2*h**3); print(f"# odd part W(h={h})={odd:.6f}")
# Richardson on odd part: W(h)=W+a h^2
W1=(r[0.01][0]-r[-0.01][0])/2e-6; W2=(r[0.02][0]-r[-0.02][0])/(2*0.02**3); W=(4*W1-W2)/3
h=0.01; f={k:P2(k*h)-2*S for k in (-2,-1,1,2)}
d3=(f[2]-2*f[1]+2*f[-1]-f[-2])/(2*h**3); U=d3/6
print(f"# W={W:.6f}  Psi'''(0)={d3:.6f} U={U:.6f}  m*=3U/W={3*U/W:.6f}")
