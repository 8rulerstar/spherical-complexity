# Theory reference values for the dynamics comparison: E_t (D=0), annealed argmax e_max, Sigma_ann(E_t), annealed zero e0,
# ground lower bound sqrt(c)*P_SK. Formulas imported read-only from ../../survey/calc/ising_mix.py (no bytecode written).
import sys, os; sys.dont_write_bytecode=True
os.environ["OPENBLAS_NUM_THREADS"]="1"
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../survey/calc"))
import numpy as np
from scipy.optimize import brentq, minimize_scalar
import ising_mix as im
def sk_sigma(e):
    t=im.t_of(2*e); return im.LOG2+im.log_ndtr(t)+im.s_of(t)**2/2-e*e
for c,p in ((1.0,3),(0.9,3),(0.9,4),(0.8,6)):
    if c==1.0:
        et,Se,e0=im.sk(); S=sk_sigma
    else:
        et=brentq(lambda e:im.D(e,c,p),0.05,1.5,xtol=1e-11); S=lambda e:im.opt(e,c,p)[1]; Se=S(et)
        e0=brentq(S,et,2.0,xtol=1e-10)
    r=minimize_scalar(lambda e:-S(e),bounds=(0.05,et),method='bounded',options={'xatol':1e-10})
    print(f"c={c} p={p} E_t={et:.8f} Sigma(E_t)={Se:.6f} e_max={r.x:.6f} Sigma_max={-r.fun:.6f} e0={e0:.6f} sqrtc*P_SK={np.sqrt(c)*im.PSK:.6f}",flush=True)

# Palm (annealed-tilt) predictions at energy e: optimal r*, ybar, V_y, D, and the expected fraction of local fields
# below delta for a stable state drawn from the annealed Palm measure: h = r + sqrt(xi') (g - gbar), g_i>= -t-s ... (truncated normal)
from scipy.stats import norm
def palm(e,c,p):
    if c==1.0:
        r=2*e; x1p=1.0
    else:
        r,_=im.opt(e,c,p); x1p,_=im.pieces(c,p)
    u=r/np.sqrt(x1p); t=im.t_of(u); s=im.s_of(t); Vg=1-s*(t+s)
    if c==1.0: ybar=2*e
    else: ybar=2*((p*e-r)/(p-2))/np.sqrt(c)
    Vy=1-(c/x1p)*(1-Vg)
    # stable fields: h_i = sqrt(xi')*(z_i + t + s)?? : in the tilt, g_i - gbar ~ N(-s? ) truncated at -u; use Lemma-2 tilt:
    # h/sqrt(xi') = u + w, w ~ N(m,1) conditioned w >= -u with m chosen so E[w]=0, i.e. w = z + m, z>=-(u+m); u+m = t.
    m=t-u
    frac=lambda d: (norm.cdf(-m + (d/np.sqrt(x1p) - u)) - norm.cdf(-t)) / norm.cdf(t)   # P(u+w < d/sqrt(xi'))
    return r,ybar,Vy,ybar+Vy-2,frac(0.05),frac(0.2)
if __name__=="__main__":
    print("# Palm predictions: c p e | r* ybar V_y D | P(h<0.05) P(h<0.2)")
    for c,p in ((1.0,3),(0.9,3),(0.9,4),(0.8,6)):
        for e in (0.60,0.6721,0.70,0.72,0.74,0.76):
            r,yb,vy,D,f1,f2=palm(e,c,p)
            print(f"{c} {p} {e:.4f} | {r:.4f} {yb:.4f} {vy:.4f} {D:+.4f} | {f1:.4f} {f2:.4f}",flush=True)
