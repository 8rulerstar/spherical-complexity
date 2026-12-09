"""Compact complementary slab with a finite conditional partner histogram multiplier."""
import sys,math
from pathlib import Path
import numpy as np
from flint import arb as A
import check as p
assert p.cfg['depth']=='0.7578' and p.cfg['bond']=='1'
theta=.9*np.array([-.95,-.77,-.587,-.399,-.231,-.095,-.017,0.,-.024,-.062,-.091,-.102,-.074])
cuts=[A('.005')+A(x) for x in ['0','.035','.08','.145','.23','.35','.55','.8','1.1','1.5','2.','2.7','3.7']]+[A('5.25')]
C=[A(float(d)).exp() for d in theta]
V=[C[0]]+[y-x for x,y in zip(C,C[1:])]+[-C[-1]]
Wt=np.array([p.hi(q) for q in V])
jumps=np.array([p.mid(c) for c in cuts])
idx=np.searchsorted(jumps,(p.cx+p.cy)/2,side='right')-1
assert min(idx)==0 and max(idx)==len(theta)-1
for i,g in enumerate(idx):assert p.cx[i]>=jumps[g]-1e-14 and p.cy[i]<=jumps[g+1]+1e-14
pmassL=[A(float(np.sum(p.wl[idx==j])-2e-14)) for j in range(len(theta))]
pmassH=[A(float(np.sum(p.wh[idx==j])+2e-14)) for j in range(len(theta))]
dtheta=sum(max(x*(-A(float(z))),y*(-A(float(z)))) for x,y,z in zip(pmassL,pmassH,theta))
def hist(cell):
    fl,fu,rl,ru,tl,tu=cell
    Qlo=4*fl*(1-fl)-1e-14;Qhi=4*fu*(1-fu)+1e-14
    lsd,usd=math.sqrt(Qlo),math.sqrt(Qhi)
    def ext(x,s,m):
        edge=np.full(len(x),-np.inf)
        for f in (fl,fu):
            q=1-2*f
            for r in (rl,ru):
                mu=s*(q*x+2*f*r*(1+p.aa*(x-p.pivot)/p.va))
                v=mu+(1-s*q)*(tu if m==1 else tl)
                edge=np.maximum(edge,m*v)
        return m*(edge+5e-10)
    pmax,pmin=ext(p.cy,1,1),ext(p.cx,1,-1)
    nmax,nmin=ext(p.cx,-1,1),ext(p.cy,-1,-1)
    def jump(mu_hi,mu_lo,lam):
        vv=np.zeros(len(p.cx))
        for h,w in zip(jumps,Wt):
            if w>0:
                z=mu_hi+lam*Qhi-h+1e-12
                prob=p.n_upper(np.where(z>=0,z/lsd,z/usd))
            else:
                z=mu_lo+lam*Qlo-h-1e-12
                prob=p.n_lower(np.where(z>=0,z/usd,z/lsd))
            vv+=w*prob
        pre=vv+1e-12
        if lam:
            pre*=p.eupper(lam*(mu_hi-p.cx)+lam*lam*Qhi/2+1e-11)
        return np.maximum(0.,pre)*(1+5e-13)
    plus=jump(pmax,pmin,0.);minus=jump(nmax,nmin,1.)
    # Jensen within source histogram bins, exact multiplier expectation on the tagged side.
    alphaL=(0.,-1.,1.,2.,-3.,4.)
    binsP=np.bincount(idx,weights=p.wh*plus,minlength=len(theta))
    choices=[]
    mincost=max(0.,tl,-tu)**2/2
    for al in alphaL:
        br=p.eupper(al*((p.cy if al>=0 else p.cx)-p.pivot+(ru if al>=0 else rl))+1e-11)
        binsM=np.bincount(idx,weights=p.wh*minus*br,minlength=len(theta))
        for xi in (-.56,-.48):
            sums=binsP+math.exp(xi)*binsM
            pp=0.
            for h,l,u in zip(sums,pmassL,pmassH):
                q=(A(float(h+max(1.,h)*1e-12))/l).log()
                pp+=p.hi(max(l*q,u*q))
            bound=pp+p.hi(dtheta)-fl*xi if xi>=0 else pp+p.hi(dtheta)-fu*xi
            choices.append(bound-mincost+1e-11)
    return min(choices)
def main():
    init=list(p.initial());init[0]=np.nextafter(.003,-np.inf);init[1]=np.nextafter(.0035,np.inf)
    stack=[tuple(init)];cap=.001674;leaves=0;nhist=0;top=-1.
    while stack:
        cell=stack.pop();val,ok=p.rectangle(cell)
        if val>=cap:
            alt=hist(cell)
            if alt<cap:nhist+=1
            val=min(val,alt)
        if val<cap:
            leaves+=1;top=max(top,val)
            continue
        fl,fu,rl,ru,tl,tu=cell
        scores=[(fu-fl)*9/max(.009,math.sqrt(fu)),(ru-rl)*max(.009,3*fu),tu-tl]
        k=2*scores.index(max(scores));c=(cell[k]+cell[k+1])/2
        if cell[k+1]-cell[k]<1e-9:raise ArithmeticError((cell,val))
        left=list(cell);right=list(cell);left[k+1]=c;right[k]=c
        stack.extend((left,right))
    assert leaves==1031 and nhist==568 and top<cap
    print('interval [.993,.994] leaves',leaves,'using histogram comparison',nhist,'upper',top)
if __name__=='__main__':main()
