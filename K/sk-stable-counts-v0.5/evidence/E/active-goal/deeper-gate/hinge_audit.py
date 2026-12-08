"""Finite-overlap screening for a piecewise-linear correction to the one-site tilt."""
import numpy as np
from hinges import evaluate
from sys import argv
p=np.array([.01549179210132811,.5441520342948575,.08001468021361308,-.037061666007680495,.0012500000000000109,.007629740204250976,-.0005730435188420382,-.5499999999999992,.3299756231397724,-.006207021222081634,.040416118798369476])
e=.758;b,v,k3,k4,eps,c5,c6=p[:7];a=1-v/(2-2*e)-eps
qs=np.r_[.015,.04,.10,.20,.30,.40,.50,.60,np.arange(.63,.99,.003),.992,.994]
for mode in ('leg','alt'):
    j,r=evaluate(e,b,v,k3,k4,a,qs,mode=mode,shape5=c5,shape6=c6,shape_hinges=p[7:])
    T=np.array([s[0] for s in r]);imax=np.nanargmax(T[(qs>=.1)])+np.count_nonzero(qs<.1)
    ihi=np.nanargmax(T[(qs>=.63)&(qs<=.982)])+np.count_nonzero(qs<.63)
    print(mode,'J',j,'max q>=.10',qs[imax],T[imax],'max .63-.982',qs[ihi],T[ihi], 'missing', qs[np.isnan(T)],flush=True)
    assert np.all(np.isfinite(T[qs<.99]))
    for q,val in zip(qs,T):
        if q>=.95 or (.68<q<.75 and val>-2e-5):print(round(q,4),val)
