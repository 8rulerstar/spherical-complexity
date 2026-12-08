"""[수치만] Dual proposals for the positive-margin subfamily at depth 3/4."""
import sys,csv
sys.dont_write_bytecode=True
from pathlib import Path
HERE=Path(__file__).absolute().parent
sys.path.insert(0,str(HERE.parents[1]/'pair'))
from rescue import one,solve
import numpy as np
e=.75
with (HERE/'dual.csv').open('w') as fp:
    w=csv.writer(fp)
    w.writerow(('e','b','slack','q','plus','minus','lam','gam','single','excess','err'))
    for b,slack in ((.1,.001),(.1,.0025),(.093,.0001)):
        l,g,S,M=one(e,b,slack)
        x=np.array([e,e,l,g])
        qs=sorted(set([0.,*[(2*i+1)/1000 for i in range(500)],.9995,.9997,.9998]))
        vals=[]
        for q in qs:
            x,score,err=solve(e,b,M,q,x)
            vals.append((q,score-2*S))
            w.writerow([e,b,slack,q,*[f'{p:.14g}' for p in x],S,score-2*S,err])
        k=max((z for z in vals if .6<z[0]<.9),key=lambda p:p[1])
        print('slack',slack,'S',S,'late peak',k,'near endpoint',vals[-1])
