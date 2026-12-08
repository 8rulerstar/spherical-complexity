"""Locate positive-margin hard pair crests with and without a fourth-moment gate."""
import csv,math,sys
from pathlib import Path
from scipy.optimize import brentq,minimize_scalar
import numpy as np
P=Path(__file__).absolute().parent
E=P.parents[1]
sys.path[:0]=[str(E/'pair'),str(E/'refinements')]
from rescue import one,solve
from polynomial import truncated,raw
def stats(e,b,slack,q):
    l,g,J,M=one(e,b,slack)
    x,rate,err=solve(e,b,M,q,[e,e,l,g])
    assert err<2e-8
    w=np.array([(1+q)/2,(1-q)/2]);h=1.82;d=2.3;k=.00144
    a=1-2*g;mu=(e+l)/a
    m=truncated(mu-b,1/math.sqrt(a),d,4);m/=m[0]
    y0=m[4]-2*h*m[2]+h*h
    ms=[raw(z-b,r,x[2]+2*b*x[3],x[3],d) for z,r in zip(x[:2],(q,-q))]
    y=np.array([m[4]-2*h*m[2]+h*h for m in ms])
    y2=np.array([m[8]-4*h*m[6]+6*h*h*m[4]-4*h**3*m[2]+h**4 for m in ms])
    v=np.array([m[2]-m[1]**2 for m in ms])
    gain=2*k*(y0-w@y)+2*k*k*(w@y2)+4*k*k*sum(v*y2/(1-2*k*y)**2)
    return rate-2*J,min(0,gain),J
def crest(e,b,slack,four):
    def value(q):
        r,g,_=stats(e,b,slack,q);return r+(g if four else 0)
    opt=minimize_scalar(lambda q:-value(q),bounds=(.70,.90),method='bounded',options={'xatol':1e-9})
    return -opt.fun,opt.x
def run():
    with (P/'search.csv').open('w') as f:
        w=csv.writer(f);w.writerow(('e','slack','fourth_moments','b','q','peak','J','at_q_.75'))
        for e in [.746,.747,.748,.749,.75,.7502,.7504,.7505,.7506,.7507,.7508,.751]:
            for four in [False,True]:
                slack=0.00001
                def target(b):return crest(e,b,slack,four)[0]+2e-6
                try:b=math.ceil(1e5*brentq(target,.0,.18,xtol=2e-10))/1e5
                except ValueError:continue
                r,q=crest(e,b,slack,four)
                p,g,J=stats(e,b,slack,.75)
                w.writerow((e,slack,int(four),b,q,r,J,p+(g if four else 0)));f.flush()
                print(e,four,b,J,q,r,flush=True)
if __name__=='__main__':run()
