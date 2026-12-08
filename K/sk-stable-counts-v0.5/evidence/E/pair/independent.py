"""[수치만] Solve the conditional normal integral from product starts without the primary branch."""
from choices import quad_solve
from pair import P,one
import csv
import numpy as np
def run():
    with (P/'independent.csv').open('w') as f:
        w=csv.writer(f);w.writerow(['level','e','q','variance_slack','pair_minus_product','stationarity_error','cumulative_continuation_steps'])
        for e,q,delta in [(.69,.5,0),(.70,.5,0),(.72,.5,0),(.74,.5,0),(.74564,.74755,1e-7),(.74565,.74755,1e-7),(.7457,.75,1e-6),(.747,.81,1e-6),(.75,.83,1e-6)]:
            l,g,S,_,_,M=one(e);x=np.array([e,e,l,g])
            seq=np.linspace(0,q,10)
            for z in seq:x,rate,err=quad_solve(e,float(z),M-delta,x)
            assert err<2e-9
            w.writerow(['[수치만]',e,q,delta,rate-2*S,err,len(seq)])
if __name__=='__main__':run()
