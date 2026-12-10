# m*(c) = 3U/W at E_t for several (c,p).  [numerical only]  Landau: continuous at E_t iff 0<m*<1.
import sys, numpy as np, rep, pair, time
sys.path.insert(0,'../../annealed/calc'); import core
from scipy.optimize import brentq
def run(c,p):
    Et=brentq(lambda x: float(core.spectral(x,c,p)[2]),0.3,1.2,xtol=1e-13); e=Et
    S=pair.Sigma(e,c,p)
    P2=lambda q: pair.Psi(q,e,c,p)[0]
    P3=lambda q: rep.Phi(np.array([[1,q,q],[q,1,q],[q,q,1]]),e,c,p)[0]
    f={}; ps={}
    for q in (0.01,-0.01,0.02,-0.02):
        ps[q]=P2(q); f[q]=P3(q)-3*ps[q]+3*S
    W1=(f[0.01]-f[-0.01])/(2*0.01**3); W2=(f[0.02]-f[-0.02])/(2*0.02**3); W=(4*W1-W2)/3
    h=0.01; d=lambda k: ps[k*h]-2*S
    d3=(d(2)-2*d(1)+2*d(-1)-d(-2))/(2*h**3); U=d3/6
    return Et,W,U,3*U/W,W1-W2
if __name__=="__main__":
  print("# c p E_t W U m*=3U/W (W(h=.01)-W(h=.02))")
  for c,p in [(float(a),int(b)) for a,b in (x.split(',') for x in sys.argv[1:])]:
    t0=time.time(); Et,W,U,m,dw=run(c,p)
    print(f"{c} {p} {Et:.10f} W={W:.6f} U={U:+.6f} m*={m:+.6f} (dW={dw:+.1e}) {time.time()-t0:.0f}s",flush=True)
