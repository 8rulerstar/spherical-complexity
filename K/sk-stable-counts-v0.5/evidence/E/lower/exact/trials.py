"""[수치만] Pick dual trials; the certification reads the table as proposals."""
import csv, sys
sys.dont_write_bytecode=True
from pathlib import Path
P=Path(__file__).absolute().parent
sys.path.insert(0,str(P.parents[1]/'pair'))
from pair import one,solve
import numpy as np

def main():
    with (P/'dual.csv').open('w') as h:
        wr=csv.writer(h)
        wr.writerow(['e','slack','q','plus','minus','lam','gam','t'])
        for e in (.69,.70,.72,.74):
            slack=.03
            l,g,s,_,t,M=one(e,slack)
            x=np.array([e,e,l,g])
            for j in range(500):
                q=(2*j+1)/1000
                x=solve(q,e,M,x)
                if x[-1]>0 and x[-1]<1.e-10:
                    x[-1]=0.
                wr.writerow([f'{e:.2f}',f'{slack:.2f}',f'{q:.3f}',*[f'{v:.14g}' for v in x],f'{t:.15g}'])
if __name__=='__main__': main()
