# Cross-check: max_e of our fixed-energy annealed exponent vs McKenna-Wu Thm 3.1 total (h=gamma=0):
# Sigma_MW = sup_{z>=0} log(2 Phi(sqrt(b/a) z)) - z^2/2, a=xi'(1), b=xi''(1).  (arXiv:2611.08374, Thm 3.1/(22))
import sys; sys.path.insert(0,sys.argv[1])
from ising_mix import *
for (c,p) in [(0.9,3),(0.5,4),(0.3,6)]:
    a=c+(1-c)*p/2; b=c+(1-c)*p*(p-1)/2
    mw=-minimize_scalar(lambda z:-(LOG2+log_ndtr(np.sqrt(b/a)*z)-z*z/2),bounds=(0,10),method='bounded').fun
    ours=-minimize_scalar(lambda e:-opt(e,c,p)[1],bounds=(0.01,1.2),method='bounded',options={'xatol':1e-9}).fun
    print(c,p,'MW',round(mw,8),'ours max_e',round(ours,8))
