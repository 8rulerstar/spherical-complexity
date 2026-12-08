"""Directed upper using the partner's observed signed energy on flipped vertices."""
from pathlib import Path
import sys,math
import numpy as np
from fractions import Fraction as F
from flint import arb as A,ctx
ctx.prec=80
case=sys.argv[1] if len(sys.argv)>1 else '.757'
assert case in ('.757','.7555','.7557','.7558')
direct=case=='.757'
here=Path(__file__).parent
raw=np.load(here/'hist757.npz' if direct else here.parent/'deep-cover'/'histogram.npz')
hx,hy,ml,mh,cp,cm=[raw[k] for k in ('hx','hy','ml','mh','cp','cm')]
m,v,a,b=(1.514,.55089,-.13848,.0527) if direct else (1.51,.537,-.139,.055)
shift=0. if direct else 2*(float(case)-.755)
alphas=np.array([0.,.25,.5,1.,2.,4.,-1.,-3.])
target={'.757':.001075,'.7555':.00070,'.7557':.00040,'.7558':.000255}[case]
def ehi(x):
    assert np.max(abs(x))<51
    y=x/256
    p=np.zeros_like(y)+1/math.factorial(10)
    for i in range(9,-1,-1):
        p=p*y+1/math.factorial(i)
    p+=8e-15
    for j in range(8):p=np.nextafter(p*p,np.inf)
    return p
P=np.array([mh*ehi(alpha*(hy if alpha>=0 else hx)+2e-12)*(1+1e-13) for alpha in alphas])
def phi(z,sign):
    if sign>0:
        ir=np.clip(np.ceil((z+1e-7)*1000),-10500,10500).astype(int)
        return np.where(z>10.499,1.,cp[ir+10500])
    ir=np.clip(np.floor((z-1e-7)*1000),-10500,10500).astype(int)
    return np.where(z< -10.499,0.,cm[ir+10500])
def hb(f):
    h=A(float(f));return float((-h*h.log()-(1-h)*(1-h).log()).upper())+1e-13
def checktile(tile):
    fl,fu,rl,ru,tl,tu=tile
    low,high=[2*math.sqrt(f*(1-f)) for f in (fl,fu)]
    def norm(z):return np.where(z>=0,z/low,z/high)
    def top(x,sg):
        c=1+a*(x-m)/v
        r=np.where(sg*c>=0,ru,rl)
        def vert(f):return sg*((1-2*f)*x+2*f*r*c)+(1-sg*(1-2*f))*tu
        return np.maximum(vert(fl),vert(fu))+1e-11
    z0=top(hy,1);z1=top(hx,-1)
    fail=max(0.,ml@phi(-norm(z0-b),-1)-3e-12)
    vminus=[]
    for lam in (0.,1.5):
        sd=4*fu*(1-fu)
        mass=phi(norm(z1-b+lam*sd),1)
        if lam:
            mass*=ehi(lam*(z1-hx)+.5*lam*lam*sd+2e-11)
        z=P@mass
        for i,alpha in enumerate(alphas):
            h=A(float(z[i]+max(1.,z[i])*5e-12)).log()+A(float(alpha))*(A(float(ru if alpha>=0 else rl))-A(str(m)))
            vminus.append(float(h.upper())+3e-12)
    neg=min(vminus)
    debit=shift*tl if tl>0 else 0.
    return hb(fu)-(1-fu)*fail+(fl if neg<0 else fu)*neg-tl*tl/2-debit+3e-11
def run():
    f0=np.nextafter(1e-5,-np.inf);f1=np.nextafter(.01,np.inf)
    todo=[(f0,f1,-7.,1.462,0.,.35)]
    ok=[];count=0
    while todo:
        tile=todo.pop();count+=1
        val=checktile(tile)
        if val<target:ok.append((*tile,val));continue
        fl,fu,rl,ru,tl,tu=tile
        widths=[(fu-fl)*9/max(.012,math.sqrt(fu)),(ru-rl)*max(.009,3*fu),tu-tl]
        k=2*widths.index(max(widths));cut=(tile[k]+tile[k+1])/2
        if tile[k+1]-tile[k]<2e-8:
            print('undecided',tile,val,flush=True);return []
        for sub in ((tile[k],cut),(cut,tile[k+1])):
            p=list(tile);p[k:k+2]=sub;todo.append(tuple(p))
    print(case,'f=[.00001,.01]',len(ok),'leaves',count,'nodes, max upper',max(z[-1] for z in ok),flush=True)
    assert count==2*len(ok)-1
    np.savetxt(here/f'flip-{case}.csv',ok,delimiter=',',fmt='%.17g')
    return ok
if __name__=='__main__':
    r,T=(1.2927,.1176) if direct else (1.2887,.11803)
    w=checktile((.01,.01,r,r,T,T))
    changed=.00060 if direct else (.00030 if case=='.7555' else .0002)
    assert w>changed
    print('same point test rejects threshold',changed,'computed upper',w)
    output=run()
    if not output:sys.exit(1)
    if case in ('.757','.7555'):assert len(output)==(7605 if direct else 10247)
