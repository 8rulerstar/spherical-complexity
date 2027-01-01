# Lang-Citro-Leuzzi-Ricci-Tersenghi arXiv:2608.20623 Fig. PD3s_log.pdf: dynamical (3+s) phase lines, f=lam q^3+(1-lam) q^s.
# Test: along the manuscript's n=1 end (marginal, y=2 sqrt B), where does the inner marginality t^2 v = 1 occur? Compare with the 2-2F line read off the figure
# (s=100: 1-lam about 0.028; rough reading) . Also at the T=0 end (static, AZ lambda_{2->2F}).
import sys
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib import *
mp.dps=30
def near(a,rho,b,target):   # near branch p with n=1 (target='n') or T=0 (target='T'): scan down from p close to 1
    f=(lambda p:data(a,rho,b,p)['n']-1) if target=='n' else (lambda p:data(a,rho,b,p)['T'])
    # near branch: n increases with eps near p=1 ; scan eps upward
    prev=None
    e=mpf(1)/(50*b)
    while e<0.6:
        val=f(1-e)
        if prev is not None and prev[1]*val<0:
            lo,hi=prev[0],e
            for _ in range(80):
                mid=(lo+hi)/2
                if f(1-mid)*prev[1]>0: lo=mid
                else: hi=mid
            return 1-(lo+hi)/2
        prev=(e,val); e*=mpf('1.03')
    return None
def row(a,rho,b):
    out=[]
    for tg in 'nT':
        p=near(a,rho,b,tg)
        if p is None: out.append(None); continue
        d=data(a,rho,b,p); out.append((p,d['t']**2*d['v'],d['n'],d['T']))
    return out
a=3
for b in [16,30,50,100,200,1000,10000]:
    print('b=',b)
    for rho in ['0.02','0.05','0.1','0.2','0.3','0.4','0.45','0.5','0.55','0.6','0.7','0.8','0.9','0.95']:
        r=mpf(rho); oml=(r/b)/((1-r)/a+r/b)
        R=row(a,r,b)
        s=f"  rho={rho} 1-lam={mp.nstr(oml,4)}"
        for nm,x in zip(('n=1 end','T=0 end'),R):
            s+= f" | {nm}: none" if x is None else f" | {nm}: p={mp.nstr(x[0],7)} t^2v={mp.nstr(x[1],5)} n={mp.nstr(x[2],4)} T={mp.nstr(x[3],3)}"
        print(s)
