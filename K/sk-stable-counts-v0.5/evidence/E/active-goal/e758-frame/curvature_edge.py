import numpy as np
from parameter_scout import full,P,s
from concurrent.futures import ProcessPoolExecutor
def solve(a):
    t=2-full.v/(2-full.m)-a-.00010;full.t=t;full.a=a
    qs=np.r_[.01,.03,.08,.15,.3,.5,np.arange(.57,.76,.01),np.arange(.93,.986,.008)]
    R=[]
    for q in qs:
        i=np.abs(s[:,0]-q).argmin()
        try:R.append(full.fit(q,s[i,1:],70,False)[0])
        except (ValueError,AssertionError):R.append(np.nan)
    R=np.array(R);mx=np.nanargmax(R);print(a,t,qs[mx],R[mx],R[0],np.nanmax(R[qs>.925]),flush=True)
if __name__=='__main__':
    with ProcessPoolExecutor(4) as pool:list(pool.map(solve,np.arange(-.134,-.093,.001)))
