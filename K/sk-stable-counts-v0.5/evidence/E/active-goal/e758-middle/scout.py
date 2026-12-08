"""Numerical symmetric stationary row pair for the translated sextic and two macroscopic GOE tests."""
from pathlib import Path
import sys
import numpy as np
from warnings import filterwarnings
home=Path(__file__).parent.parent
sys.path.insert(0,str(home/"second-residual"))
sys.path.insert(0,str(home/"deeper-gate"))
import pair,higher8
filterwarnings('ignore',category=RuntimeWarning)
def profile(t,qs,mode):
    higher8.gate=lambda q,x,y,m,v,a:pair.gate(q,x,y,m,v,a,t)
    j,z=higher8.evaluate(.758,.0054,.544702,.0555771,-.033772,-.125739,qs,mode=mode,shape5=.00923232,shape6=-.000894866,cap=5.2504)
    j-=(t-1-np.log(t))/2
    for q,row in zip(qs,z):
        print(t,mode,j, q,*row,flush=True)
    return z
if __name__=='__main__':
    qs=[.01,.03,.06,.1,.2,.3,.4,.5,.55,.60,*np.arange(.63,.88,.01),.89,.90,.92,.93,.94,.95,.96,.97,.975,.98,.985,.99,.992,.994,.995,.9952]
    for m in ['leg','alt']:profile(.99,qs,m)
