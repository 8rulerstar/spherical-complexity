"""Propose field laws on translation orbits, and two-block trials at their endpoints."""
from pathlib import Path
import argparse, csv, math, sys
from decimal import Decimal as D
H=Path(__file__).absolute().parent
sys.path.insert(0,str(H.parent/'pair'))
from rescue import one,solve
from scipy.optimize import minimize_scalar
import numpy as np
def single(e,b,v):
    return one(e,b,2-2*e-v)
def crest(e,b,v,q):
    l,g,J,M=single(e,b,v)
    x,score,err=solve(e,b,M,q,np.array([e*(1+q*.4),e*(1-q*.4),l,g]))
    assert err < 2e-8
    return score-2*J
def propose():
    for e in (.7457,.746,.747,.748,.749,.75):
        v=2-2*e-.0001
        for b in np.arange(0,.101,.001):
            # Bracket the finite-overlap competing peak, then refine it.
            opt=minimize_scalar(lambda q:-crest(e,b,v,q),bounds=(.65,.91),method='bounded')
            edge= -opt.fun
            if edge < -2.5e-5:
                print(e,round(b,3),v,single(e,b,v)[2],opt.x,edge,flush=True);break
def table():
    with (H/'segments.csv').open() as f:segments=list(csv.DictReader(f))
    with (H/'trials.csv').open('w') as f:
        wr=csv.writer(f);wr.writerow(('family','side','e','b','v','q','plus','minus','lam','gam','single','excess','residual'))
        for seg in segments:
            er,br,v=map(D,(seg['e_right'],seg['b_right'],seg['variance']))
            for label,ev in (('left',D(seg['e_left'])),('right',er)):
                bv=br+2*(ev-er)
                e,b,vf=map(float,(ev,bv,v))
                l,g,J,M=single(e,b,vf);x=np.array([e,e,l,g])
                for q in [0.,*[(2*i+1)/1000 for i in range(500)],.9995,.9997,.9998,.9999]:
                    x,R,err=solve(e,b,M,q,x)
                    assert err<2e-6 and x[-1]<=1e-10
                    wr.writerow((seg['family'],label,ev,bv,v,q,*[f'{u:.15g}' for u in x],J,R-2*J,err))
                f.flush()
if __name__=='__main__':
    if 'table' in sys.argv:table()
    else:propose()
