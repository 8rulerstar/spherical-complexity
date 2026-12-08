"""Propose pair duals at two positive margins. Verification uses directed arithmetic."""
from pathlib import Path
import csv,sys
P=Path(__file__).absolute().parent
sys.path.insert(0,str(P.parent/'pair'))
from rescue import one,solve
import numpy as np
with (P/'dual.csv').open('w') as out:
    w=csv.writer(out);w.writerow(('e','b','slack','q','plus','minus','lam','gam','single','excess','error'))
    for e in (.72,.74):
        for b in (.01,.093):
            slack=.001
            l,g,s,M=one(e,b,slack)
            x=np.array([e,e,l,g])
            for q in [0.,*[(j+.5)/100 for j in range(100)],.998]:
                x,score,err=solve(e,b,M,q,x)
                assert err<2e-7
                w.writerow((e,b,slack,q,*x,s,score-2*s,err))
