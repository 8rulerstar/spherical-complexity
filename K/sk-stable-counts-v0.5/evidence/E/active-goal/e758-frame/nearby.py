"""Prepare feasible continuous bin-coupling witnesses at two alternative scalar targets."""
from pathlib import Path
import sys
import numpy as np
P=Path(__file__).parent;sys.path.insert(0,str(P.parent/'e758-middle'))
import full
for q,t in [(.69,.99),(.72,.98)]:
    a=-.12;full.a=a;full.t=t
    table=np.loadtxt(P/f'branch-{a}-{t}-67.txt');p=table[np.abs(table[:,0]-q).argmin(),2:]
    n=256;z=full.fit(q,p,n,True,True)
    ex,A,C,eta,lam=z[:5]
    s=-1;den=1+s*q;r=np.sqrt(full.v);rr=1+s*C-A*A/den;dd=s*r*A/den
    ell=2*rr*(lam+2*eta*dd)/(1-4*eta*rr);var=1/(1-2*eta*rr)
    print(q,'256-cell score',ex,'A,C',A,C,'negative parity parameters',ell,var)
    np.savetxt(P/f'potential-{q}-256.txt',np.r_[z[-1],z[-2]],fmt='%.16g')
