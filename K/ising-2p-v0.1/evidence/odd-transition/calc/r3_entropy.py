# Route (B)+Parisi entropy: compare Sigma(e) with s_up(y*(e)) (1RSB upper bound of the quenched number of ALL
# configurations at component energies y*(e)).  s_up > Sigma means this comparison gives nothing.
import sys,time,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from r3_parisi import *
c,p=0.5,3
for e in [0.70,0.74,0.76,0.78]:
    t=time.time()
    y2,_=core.opt_y2(e,c,p); y2=float(y2)
    S=float(core.Sigma(e,c,p))
    s1,bb=s_up(y2,e-y2,c,p,1)
    print(f"e={e} y2*={y2:.5f} Sigma={S:.6f} Sig_y={Sig_y(e,y2,c,p):.6f} s_up1(y*)={s1:.6f} beta={bb} t={time.time()-t:.1f}",flush=True)
