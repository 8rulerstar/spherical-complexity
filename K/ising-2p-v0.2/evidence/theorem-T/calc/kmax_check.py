"""Check of side conditions in THEOREM-T.md sec 6 (T_Omega) for (c,p)=(0.9,3), b=0  [numerical only]:
 (H_K)  2log2 + 2|theta|eta - (KMAX-L)^2/4 - 2Sigma(e) < 0,  KMAX=4.5, L=2+2eta, theta=-Sigma'(e)
        (tail of ||B||_F^2 = (2/N) chi^2_3 has rate K^2/4)
 (H_low) eta_low = RMAX-(4+2eta) with RMAX=4.5; Gaussian-concentration rate eta_low^2/4 vs max_q (Psi-2Sigma)
 also GOE lower-edge LDP rate I(2+eta_low)=0.5*int_2^x sqrt(t^2-4)dt for comparison."""
import os,sys,numpy as np
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'../../annealed/calc'))
import core
c,p=0.9,3
def I(x): return 0.5*(x/2*np.sqrt(x*x-4)-2*np.log(x+np.sqrt(x*x-4))+2*np.log(2))
for e in (0.6800,0.6810579,0.68133):
    h=1e-5; S=float(core.Sigma(e,c,p,0.0)); th=-(float(core.Sigma(e+h,c,p,0.0))-float(core.Sigma(e-h,c,p,0.0)))/(2*h)
    for eta in (0.005,0.02):
        L=2+2*eta; K=4.5-L; el=4.5-(4+2*eta)
        HK=2*np.log(2)+2*abs(th)*eta-K*K/4-2*S
        print(f"e={e} Sigma={S:.6f} theta={th:+.6f} eta={eta}: H_K value={HK:+.4f} (<0 needed); eta_low={el:.3f} rate eta_low^2/4={el*el/4:.4f}, I_GOE={I(2+el):.4f}")
