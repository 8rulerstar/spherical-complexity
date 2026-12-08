"""Independent numerical comparison of all certified support-plane normalizers."""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import logsumexp,roots_legendre
from pathlib import Path
import sys
root=Path(__file__).parent
m,v,a,e,b,L=1.514,.55089,-.13848,.757,.0527,8.5
g,k3,k4=-.124987897809,.08322,-.01485
def p(x,l):
    z=(x-m)/.7
    return -(x-e)**2/2+l*z+g*z*z+k3*z**3+k4*z**4
def expectation(l,i):
    return quad(lambda x:((x-m)/.7)**i*np.exp(p(x,l)),b,L,epsabs=1e-13,epsrel=1e-13)[0]
l=brentq(lambda l:expectation(l,1),.23,.25,xtol=5e-16)
z0=expectation(l,0)
T=np.array([expectation(l,i)/z0 for i in range(1,5)])
v=.49*T[1]
def prepare(n):
    xx,ww=roots_legendre(n)
    ends=[b,.8,1.8,3.1,5.,L]
    xs=[];ws=[]
    for a_,b_ in zip(ends,ends[1:]):
        xs.append(a_+(xx+1)*(b_-a_)/2);ws.append(ww*(b_-a_)/2)
    x=np.concatenate(xs);w=np.concatenate(ws)
    t=(x-m)/.7;u=(x-m)/np.sqrt(v)
    P=np.array([t**i for i in range(1,5)])-T[:,None]
    lw=np.log(w/z0)+p(x,l)
    return lw,P,(u[:,None]+u)/2,u[:,None]*u
def evaluate(t,env):
    lw,P,mean,prod=env
    s=lw+t[:4]@P;M=s[:,None]+s;N=t[4]*mean+t[5]*prod
    return np.array([logsumexp(M+N),logsumexp(M-N)])
def main():
    keys=set()
    for file in root.glob('tile-*.log'):
        row=file.read_text().split()
        if float(row[2])<=.98:keys.update(row[6:])
    env=prepare(36);fine=prepare(75);finest=prepare(150)
    largest=0;count=0
    for key in sorted(keys):
        mult=np.loadtxt(root/f'planes-{key}.txt',ndmin=2)
        values=np.loadtxt(root/f'integrals-{key}.txt',ndmin=2)
        for t,res in zip(mult,values):
            lo,hi=res[[1,3]],res[[2,4]]
            result=evaluate(t[2:8],env)
            dist=np.maximum(lo-result,result-hi).max()
            if dist>2e-8:
                result=evaluate(t[2:8],fine)
                dist=np.maximum(lo-result,result-hi).max()
            if dist>2e-8:
                result=evaluate(t[2:8],finest)
                dist=np.maximum(lo-result,result-hi).max()
            largest=max(largest,dist)
            assert dist<4e-7,(key,result,lo,hi,dist)
            count+=2
    assert count>1000
    print(f'{len(keys)} anchors; {count} directed unilateral normalizers; largest numerical departure {largest:.3g}')
if __name__=='__main__':main()
