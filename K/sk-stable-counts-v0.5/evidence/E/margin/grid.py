"""[수치만] Positive-margin lower curve and spectral and packing trial upper curves."""
import csv
import math
from functools import lru_cache
from pathlib import Path

base=Path(__file__).absolute().parent
P_HI=.763430096
def mills(t):
    f=.5*math.erfc(-t/math.sqrt(2))
    s=math.exp(-.5*t*t)/(math.sqrt(2*math.pi)*f)
    v=1-s*(t+s)
    return s,v,math.log(2*f)+s*s/2

def increasing(fun,a,b):
    assert fun(a)<=0<=fun(b)
    for _ in range(49):
        m=(a+b)/2
        if fun(m)>0:b=m
        else:a=m
    return (a+b)/2
tc=increasing(lambda t:(t+mills(t)[0])+mills(t)[1]-2,.5,1.5)
ec=(tc+mills(tc)[0])/2
tx=increasing(lambda t:mills(t)[2]-(1-mills(t)[1]/2)**2,.4,1.0)
ex=1-mills(tx)[1]/2
@lru_cache(12000)
def properties(u):
    t=increasing(lambda t:t+mills(t)[0]-2*u,.1,3)
    s,v,g=mills(t)
    sigma=g-u*u
    if u<=ec:
        return sigma,u-s,0.
    theta=u+math.sqrt(max(0.,u*u-1+v))
    gap=(theta-1)**2/theta
    return sigma,u-s,gap*gap/4

def minimize(fun,a,b,iterations=45):
    ratio=(math.sqrt(5)-1)/2
    x,y=b-ratio*(b-a),a+ratio*(b-a)
    vx,vy=fun(x),fun(y)
    for _ in range(iterations):
        if vx<vy:
            b,y,vy=y,x,vx
            x=b-ratio*(b-a);vx=fun(x)
        else:
            a,x,vx=x,y,vy
            y=a+ratio*(b-a);vy=fun(y)
    return min((vx,x),(vy,y))

def h2(x):
    return -x*math.log(x)-(1-x)*math.log1p(-x)

def row(e):
    anneal,_,oldpen=properties(e)
    if e<=ec:
        t=increasing(lambda t:t+mills(t)[0]-2*e,.4,1.5);b=0.
        raw=anneal
    else:
        t=increasing(lambda t:mills(t)[1]-2*(1-e),-.2,1.2)
        s,v,g=mills(t)
        b=2*e-t-s
        raw=g-e*e
    lower=max(0.,raw)
    def trial(u):
        S,lam,pen=properties(u)
        return max(0.,S+2*lam*(u-e)-pen)
    u0=max(ec,e)
    tval,ut=min((trial(u0),u0),minimize(trial,u0,1.08))
    def pack(delta):
        return h2(delta)+max(0.,P_HI**2-e**2)/(4*delta*(1-delta))
    pval,dt=min(minimize(pack,1e-12,.18),(pack(.5),.5))
    old=max(0.,anneal-oldpen)
    if e>=P_HI:
        pval=0.;dt=0.
    hard,key=min((old,'matched_spectral'),(tval,'auxiliary_spectral'),(pval,'packing' if e<P_HI else 'ground_cap'))
    assert hard+5e-13>=lower
    return (e,lower,anneal,old,ut,tval,dt,pval,hard,max(0.,hard-lower),key,b,raw)

if __name__=='__main__':
    energies=sorted(set([ec,ex,P_HI,.76317,.71872,.718728,.718729]+[i/10000 for i in range(6722,7635)]))
    labels=('e','A_lower','annealed','old_spectral','auxiliary_u','auxiliary_upper','packing_delta','packing_upper','hard_upper','width','active_upper','margin','raw_margin_rate')
    rows=[row(e) for e in energies]
    with (base/'curve.csv').open('w') as out:
        writer=csv.writer(out)
        writer.writerow(labels)
        writer.writerows([[x if isinstance(x,str) else format(x,'.16g') for x in rr] for rr in rows])
    for target in (.68,.69,.70,.71,ex,.74,.75,.76,.76317,P_HI):
        rr=row(target)
        print('[수치만]',*(f'{k}={v:.12g}' for k,v in zip(('e','A','annealed','old','u','aux','delta','packing','U','width'),rr[:10])),rr[10])
    print('[수치만] e_C',ec,'e_cross',ex,'size',len(rows))
    switches=[(r[0],r[10]) for prev,r in zip(rows,rows[1:]) if prev[10]!=r[10]]
    print('[수치만] sampled active-upper changes',switches)
