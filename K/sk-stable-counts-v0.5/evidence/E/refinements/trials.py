"""[수치만] Decimal proposals, with no rounding used to decide certificate signs."""
from pathlib import Path
import csv,sys
import numpy as np
D=Path(__file__).absolute().parent;sys.path.insert(0,str(D.parent/'pair'))
from pair import one,solve,evaluate
with (D/'trials.csv').open('w') as out:
   w=csv.writer(out)
   w.writerow(['e','q','a','b','l','g','t','z2','l2','g2','objective'])
   for e in [.74565,.7457,.74574]:
       l,g,J,A,t,M=one(e);x=np.array([e,e,l,g])
       for i in range(500):
           q=(2*i+1)/1000
           x=solve(q,e,M,x)
           coeff=((x[0]+x[1])/2-e,x[2]-l,x[3]-g)
           w.writerow([str(e),q,*x,t,*[a/(q*q) for a in coeff],evaluate(x,q,e,M)[2]-2*J])
