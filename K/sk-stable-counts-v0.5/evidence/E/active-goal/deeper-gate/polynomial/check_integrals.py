"""Independent numerical comparison of all certified support-plane normalizers."""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import logsumexp,roots_legendre
from pathlib import Path
import sys
root=Path(__file__).parent
import json
cfg=json.loads((root/'law.json').read_text());e,b,L,a=map(float,[cfg[k] for k in ['e','b','L','a']]);m=2*e
coef=list(map(float,cfg['coeffs']));N=int(cfg['moments'])
def p(x,l):
    t=(x-m)/.7;f=0
    for c in reversed([l,*coef]):f=(f+c)*t
    return -(x-e)**2/2+f
def expectation(l,i):
    return quad(lambda x:((x-m)/.7)**i*np.exp(p(x,l)),b,L,epsabs=1e-13,epsrel=1e-13)[0]
l=brentq(lambda l:expectation(l,1),float(cfg["lcenter"])-.1,float(cfg["lcenter"])+.1,xtol=5e-16)
z0=expectation(l,0)
T=np.array([expectation(l,i)/z0 for i in range(1,N+1)])
v=.49*T[1]
def prepare(n):
    xx,ww=roots_legendre(n)
    ends=[b,.8,1.8,3.1,5.,L]
    xs=[];ws=[]
    for a_,b_ in zip(ends,ends[1:]):
        xs.append(a_+(xx+1)*(b_-a_)/2);ws.append(ww*(b_-a_)/2)
    x=np.concatenate(xs);w=np.concatenate(ws)
    t=(x-m)/.7;u=(x-m)/np.sqrt(v)
    P=np.array([t**i for i in range(1,N+1)])-T[:,None]
    lw=np.log(w/z0)+p(x,l)
    return lw,P,(u[:,None]+u)/2,u[:,None]*u
def evaluate(t,env):
    lw,P,mean,prod=env
    s=lw+t[:-2]@P;M=s[:,None]+s;N=t[-2]*mean+t[-1]*prod
    return np.array([logsumexp(M+N),logsumexp(M-N)])
def main():
    keys=set()
    for fn in (root/'selected.txt').read_text().splitlines():
        row=(root/fn).read_text().split()
        if float(row[2])<=.994:keys.update(row[6:])
    env=prepare(36);fine=prepare(75);finest=prepare(150)
    largest=0;count=0
    for key in sorted(keys):
        mult=np.loadtxt(root/f'planes-{key}.txt',ndmin=2)
        values=np.loadtxt(root/f'integrals-{key}.txt',ndmin=2)
        for t,res in zip(mult,values):
            lo,hi=res[[1,3]],res[[2,4]]
            result=evaluate(t[2:-2],env)
            dist=np.maximum(lo-result,result-hi).max()
            if dist>2e-8:
                result=evaluate(t[2:-2],fine)
                dist=np.maximum(lo-result,result-hi).max()
            if dist>2e-8:
                result=evaluate(t[2:-2],finest)
                dist=np.maximum(lo-result,result-hi).max()
            largest=max(largest,dist)
            assert dist<4e-7,(key,result,lo,hi,dist)
            count+=2
    assert count>1000
    print(f'{len(keys)} anchors; {count} directed unilateral normalizers; largest numerical departure {largest:.3g}')
if __name__=='__main__':main()
