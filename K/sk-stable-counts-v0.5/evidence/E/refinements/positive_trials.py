"""[수치만] Proposals for the nonzero margin test."""
from pathlib import Path
import csv,sys
import numpy as np
D=Path(__file__).absolute().parent;sys.path.insert(0,str(D.parent/'pair'))
from rescue import one,solve
with (D/'positive-trials.csv').open('w') as f:
 w=csv.writer(f);w.writerow(['b','q','a','bshift','l','g','z2','l2','g2'])
 for b in [.09025,.09]:
    e=.75;l,g,J,M=one(e,b,0);x=np.array([e,e,l,g])
    for q in [*( (2*j+1)/1000 for j in range(499)),.9985,.9991,.99935,.9995]:
        x,val,err=solve(e,b,M,q,x);assert err<1e-8
        d=((x[0]+x[1])/2-e,x[2]-l,x[3]-g)
        w.writerow([b,q,*x,*[z/q**2 for z in d]])
