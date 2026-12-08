"""Directed finite Parisi paths and Laplace-class vector pressure at .760/.762."""
from pathlib import Path
from flint import arb as A,ctx
import numpy as np
import sys,csv,math
D=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(D/'ground-lower'))
import ground_midpoint as M
ctx.prec=105
def cdf(x):return (-x/A(2).sqrt()).erfc()/2
params={'.760':('5.30544','1.00283','.94264'),'.762':('7.41726','1.00138','.97005')}
def path(e,many=True):
    if many=='refined':
        pars={'.760':['5.30596','.943349','.986079','.072327','.013496'],
              '.762':['7.42227','.970560','.988491','.047981','.010006'],
              '.763':['14.22215','.99210435','.992379','.024758','.006167']}
        B,Q,scale,shape,add=map(A,pars[e]);ts=[A(0)];cs=[]
        for row in csv.DictReader((D/'ground-ceiling'/'trial-22.csv').open()):
            l,r=A(row['q_left']),A(row['q_right'])
            if l<Q:
                top=min(r,Q);mid=(l+top)/2;ts.append(top);cs.append(A(row['gamma'])*(scale+shape*(mid-A('.65')))+add)
        assert all(x<y for x,y in zip(cs,cs[1:])) and cs[0]>0 and cs[-1]<B
        return B,ts,cs
    if not many:return A('5.24'),list(map(A,['0','.4124','.7530','.9345'])),list(map(A,['.2703','.7974','1.6115']))
    B,scale,top=map(A,params[e]);ts=[A(0)];ms=[]
    for row in csv.DictReader((D/'ground-ceiling'/'trial-16.csv').open()):
        if A(row['q_left'])<top:
            ms.append(A(row['gamma'])*scale);ts.append(min(A(row['q_right']),top))
    assert ms[-1]<B and all(x<y for x,y in zip(ms,ms[1:])) and ts[-1].contains(top)
    return B,ts,ms
def rec(e,many,den,z,b1,copies=1):
    B,qs,ms=path(e,many);widths=[r-l for l,r in zip(qs,qs[1:])];h=A(1)/den
    radii=[math.ceil(M.up((c*w+10*w.sqrt())/h))+1 for c,w in zip(ms,widths)];L=np.cumsum([0]+radii)
    lo=np.empty(L[-1]+1);hi=lo.copy();C=abs(B-2*b1)
    for i in range(len(lo)):
        x=h*i
        # Terminal divided by B, after subtracting |x| in folded coordinates.
        val=A(1)+(-2*B*x).exp()
        if z>0:
            for j in range(1,copies+1):
                C=abs(B-2*j*b1)
                val+=math.comb(copies,j)*z**j*((-(B-C)*x).exp()+(-(B+C)*x).exp())
        val=val.log()/B
        lo[i]=M.down(val);hi[i]=M.up(val)
    data=(lo,hi);sup=(2*(1+z)**copies).log()/B
    for j in reversed(range(len(ms))):
        upcoming=(widths[j+1],ms[j+1]) if j<len(ms)-1 else (A(1),B)
        data,sup=M.next_step(data,int(L[j]),radii[j],widths[j],ms[j],h,sup,upcoming)
    action=sum(c*(r*r-l*l) for c,l,r in zip(ms,qs,qs[1:]))/4
    correction=B*(B*(1-qs[-1])**2/4-action-A(e))
    return B*A(float(data[0][0])).union(A(float(data[1][0])))+correction
def poor(e,b1,L0,k,s):
    m=2*A(e);d=2-m;u=A('.35869255451929');l=A('1.67567610569261')
    g=-u*u/(2*(1+u)*d);prec=1-2*g;rt=prec.sqrt();t=l/rt
    angular=(2*cdf(t)).log()-prec.log()/2+l*l/(2*prec)+m*m/4-l*m-g*(m*m+d*(1+u))-(u.log1p()-u+u*u/2)/2
    def lap(z):return (z*l/prec+z*z/(2*prec)).exp()*cdf(t+z/rt)/cdf(t)
    coeff=A(1);z=A(0)
    for j in range(18):
        z+=coeff*lap(k-2*j*b1)
        if j==16:hi=z.upper()
        coeff*=(-s)/(j+1)
    assert z>0 and hi>0 and s>0
    vals=z.lower().union(hi)
    raw_t=A('1.35');raw=(2*cdf(raw_t)).log()+raw_t**2/2-raw_t*m+m*m/4
    assert raw-(A(2).log()-A('.5'))/2<0
    return angular+vals.log()-k*m+s*L0
richpoints={False:['.164279','.00023243','.00089596','-.116054','.576165'],True:['.1612870','.000193947','.00079745','-.121526','.608208']}
def run(e,many,den):
    B,qs,cs=path(e,many);base=rec(e,many,den,A(0),B/2)
    print(e,'many',many,'den',den,'layers',len(cs),'base',base.lower(),base.upper(),flush=True)
    assert base>0 and (base.upper()-base.lower())<A('.0000006')
    if e=='.762':return
    L0,f,z,k,s=map(A,richpoints[many]);b1=B*A('.155');b0=B-b1
    target=rec(e,many,den,z,b1)-f*z.log()-2*f*b0*b1*(1-f-qs[-1])+f*(f/L0).log()-f+(2*b1*A('2.001')+1/(2*(1-f/L0)))*f*f/L0
    small=poor(e,b1,L0,k,s)
    assert f<1-qs[-1] and f<L0 and f>0 and max(target.upper(),small.upper())<base.lower()
    print('rich',target.lower(),target.upper(),'deficient',small.lower(),small.upper(),'combined',max(target.upper(),small.upper()),flush=True)
    wrong=A('.0252775' if many else '.0255165')
    assert max(target.lower(),small.lower())>wrong
    print('degree-two upper cutoff rejects',wrong,flush=True)
if __name__=='__main__':
    for e,many in [('.760',False),('.760',True),('.762',True)]:
        run(e,many,710)
