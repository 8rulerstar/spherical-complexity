"""[수치만] Continuation in replica parameter, Table I check, independent quadrature orders."""
import sys
sys.dont_write_bytecode=True
import csv
import numpy as np
from scipy.optimize import brentq
from tap import ROOT,solve
DEPTHS=[.675,.68,.70,.72,.74,.75,.76,.7631667265,.764,.765,.7652]
def run():
    guess=[.875,.055,-.004,.00005,.16]
    with (ROOT/'table-check.csv').open('w') as f:
        c=csv.writer(f)
        c.writerow(('quad_order','y_at_sigma_zero','depth_at_zero','abs_gap_from_table_II','abs_gap_from_table_I_rounded','q','m','residual'))
        for level in (6,8,12,16,22):
            sig=lambda y:solve(y,guess,level)[3]
            y0=brentq(sig,4.,4.03,xtol=3e-13)
            guess,err,e,s,n=solve(y0,guess,level)
            c.writerow((level,y0,e,abs(e-.765203540763),abs(e-.76520),guess[0],guess[-1],err))
            print('T=0 root',level,y0,e,s,err,flush=True)
    ys=list(np.linspace(y0,.90,151))+[.89,.88,.87,.86,.85,.845,.84,.838,.836,.835,.834,.8335,.833,.8325,.83225,.8321,.83207]
    out=[]
    for y in ys:
        g,r,e,s,n=solve(y,guess,14,400)
        if r>2e-8:
            print('stop',y,r,e,s,g,flush=True)
            break
        guess=g
        out.append((y,e,s,*g,r,n))
    with (ROOT/'tap-curve.csv').open('w') as f:
        c=csv.writer(f);c.writerow(('y','depth','Sigma_TAP','q','k_A','k_A1','conditional_variance','m1','residual','nfev'));c.writerows(out)
    print('points',len(out),'last',out[-1],flush=True)
    with (ROOT/'depth-slices.csv').open('w') as f:
        c=csv.writer(f); c.writerow(('target_depth','y','Sigma_TAP','quadrature_gap','residual'))
        for depth in DEPTHS:
            candidates=[(hi,lo) for hi,lo in zip(out,out[1:]) if lo[1]<=depth<=hi[1]]
            if not candidates:continue
            hi,lo=candidates[0]
            g=np.array(hi[3:8])
            fun=lambda y:solve(y,g,18)[2]-depth
            yy=brentq(fun,lo[0]-.000001,hi[0]+.000001,xtol=1e-13)
            g,r,e,s,n=solve(yy,g,18)
            gh,rh,eh,sh,nh=solve(yy,g,24)
            c.writerow((depth,yy,s,abs(sh-s),max(r,rh)))
if __name__=='__main__':run()
