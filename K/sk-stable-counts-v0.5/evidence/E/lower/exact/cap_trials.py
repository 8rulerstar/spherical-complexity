"""[수치만] Feasible dual proposals at the requested variance cap."""
import csv, sys
from pathlib import Path
P=Path(__file__).absolute().parent
sys.path.insert(0,str(P.parents[1]/'pair'))
from pair import one,solve
import numpy as np

def main():
    with (P/'cap-dual.csv').open('w') as h,(P/'cap-taylor.csv').open('w') as hh:
        wr, wc=csv.writer(h),csv.writer(hh)
        wr.writerow(['e','slack','q','plus','minus','lam','gam','t'])
        wc.writerow(['e','shift2','lin2','quad2'])
        for e in (.69,.70,.72,.74):
            l,g,s,_,t,M=one(e)
            x=np.array([e,e,l,g])
            for j in range(500):
                q=(2*j+1)/1000
                x=solve(q,e,M,x)
                if x[-1]>0 and x[-1]<1.e-10:
                    x[-1]=0.
                wr.writerow([f'{e:.2f}',0,f'{q:.3f}',*[f'{v:.14g}' for v in x],f'{t:.15g}'])
                if j==2:
                    wc.writerow([f'{e:.2f}',*[f'{v/q**2:.6f}' for v in ((x[0]+x[1])/2-e,x[2]-l,x[3]-g)]])
if __name__=='__main__':
    main()
