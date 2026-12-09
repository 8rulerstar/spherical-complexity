import numpy as np, m3, iv
from iv import IV
from tm2 import TM2
from scipy.stats import multivariate_normal
from scipy.special import ndtr
qc=np.array([0.3,-0.2]); ec=np.array([0.5,0.1]); h=np.array([1e-3,1e-2])
Q=TM2.var(0,qc,None,h,h); E=TM2.var(1,ec,None,h,h)
f=((Q*E+1.0).log()+(Q.sqr()+E).sqrt()-Q.recip()).exp()
g=lambda q,e: np.exp(np.log(q*e+1)+np.sqrt(q*q+e)-1/q)
rg=f.range()
for b in range(2):
    xs=[g(qc[b]+a,ec[b]+d) for a in np.linspace(-h[b],h[b],21) for d in np.linspace(-h[b],h[b],21)]
    print(b, min(xs)>=rg.lo[b], max(xs)<=rg.hi[b], rg.lo[b],min(xs),max(xs),rg.hi[b])
H=Q+E*0.5; K=E-Q; Rr=Q*0.3
P=TM2.Phi2(H,K,Rr); rg=P.range()
for b in range(2):
    xs=[multivariate_normal.cdf([qc[b]+a+(ec[b]+d)/2,ec[b]+d-qc[b]-a],cov=[[1,0.3*(qc[b]+a)],[0.3*(qc[b]+a),1]]) for a in np.linspace(-h[b],h[b],7) for d in np.linspace(-h[b],h[b],7)]
    print(b, min(xs)>=rg.lo[b]-1e-9, max(xs)<=rg.hi[b]+1e-9, rg.lo[b],min(xs),max(xs),rg.hi[b], (rg.hi-rg.lo)[b])
