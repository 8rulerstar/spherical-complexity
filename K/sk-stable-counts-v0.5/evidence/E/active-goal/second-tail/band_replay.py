"""Outward independent replay for the extra signed histogram on [.993,.994]."""
import math
from fractions import Fraction
import numpy as np
from flint import arb as A
import replay as p
assert p.cfg['depth']=='0.7578' and p.cfg['bond']=='1'
I,add,mul,sub,div,binmul,neg,phi=p.I,p.add,p.mul,p.sub,p.div,p.binmul,p.neg,p.cdf
theta=.9*np.array([-.95,-.77,-.587,-.399,-.231,-.095,-.017,0.,-.024,-.062,-.091,-.102,-.074])
br=[Fraction('0.005')+Fraction(x) for x in ['0','.035','.08','.145','.23','.35','.55','.8','1.1','1.5','2.','2.7','3.7']]+[Fraction('5.25')]
grid=[A(x.numerator)/x.denominator for x in br]
xb,ww=p.grid(br);kk=np.searchsorted(np.array([float(x) for x in br]),(xb[0]+xb[1])/2)-1
assert min(kk)==0 and max(kk)==12
wts=[];factors=[]
for j,w in enumerate(theta):
    mask=(kk==j);lo,hi=p.pos_sum((ww[0][mask],ww[1][mask]))
    wts.append(A(float(lo)).union(A(float(hi))));factors.append(A(float(w)).exp())
jump=[factors[0]]+[y-x for x,y in zip(factors,factors[1:])]+[-factors[-1]]
hcost=-sum(A(float(x))*y for x,y in zip(theta,wts))
xbm=sub(xb,p.mm)
co=add(I(1),div(mul(p.aa,xbm),p.vv))
def intarb(z):return A(float(z[0])).union(A(float(z[1])))
alphas=(0,-1,1,2,-3,4)
alphaW={}
for al in alphas:
    t=mul(I(al),xbm)
    expi=(np.array([p.tolo(A(float(z)).exp()) for z in t[0]]),
          np.array([p.tohi(A(float(z)).exp()) for z in t[1]]))
    alphaW[al]=binmul(ww,expi)
def hist(cell):
    fl,fu,rl,ru,tl,tu=cell
    ql=4*A(float(fl))*(1-A(float(fl)));qh=4*A(float(fu))*(1-A(float(fu)))
    Q=ql.union(qh);sd=p.fromarb(Q.sqrt())
    def row(sign,lam):
        low=[];high=[]
        for f in (fl,fu):
            fd=mul(I(2),I(f));q=sub(I(1),fd)
            for r in (rl,ru):
                mu=add(mul(I(sign),add(mul(q,xb),mul(mul(fd,I(r)),co))),mul(sub(I(1),mul(I(sign),q)),I(tl,tu)))
                low.append(mu[0]);high.append(mu[1])
        mu=(np.minimum.reduce(low),np.maximum.reduce(high));cc=add(mu,p.fromarb(lam*Q))
        out=I(0.)
        for h,d in zip(grid,jump):
            out=add(out,mul(p.fromarb(d),phi(div(sub(cc,p.fromarb(h)),sd))))
        if lam:
            pref=add(mul(I(lam),sub(mu,xb)),p.fromarb((lam*lam/2)*Q))
            out=mul(out,p.iexp(pref))
        return (np.maximum(0.,out[0]),np.maximum(0.,out[1]))
    pos=row(1,0);minus=row(-1,1)
    def bins(x):
        return [intarb(p.pos_sum((x[0][kk==j],x[1][kk==j]))) for j in range(len(theta))]
    bp=bins(binmul(ww,pos));vals=[]
    ri=A(float(rl)).union(A(float(ru)));fi=A(float(fl)).union(A(float(fu)))
    cost=A(float(max(0.,tl,-tu)))**2/2
    back=A(float(max(abs(tl),abs(tu))))**2/2
    for al in alphas:
        bn=bins(binmul(alphaW[al],minus))
        for xi in (-.56,-.48):
            # Small bottom endpoints are bounded separately before taking logarithms.
            z=(A(float(xi))+al*ri).exp()
            v=hcost-fi*A(float(xi));top=v.upper();bottom=v.lower()
            for e,h,wt in zip(bp,bn,wts):
                mass=e+z*h
                hi=(mass.upper()/wt.lower()).log().upper()
                top+=(wt*hi).upper()
                if mass.lower()<=0:bottom=A.neg_inf()
                elif bottom.is_finite():
                    lo=(mass.lower()/wt.upper()).log().lower()
                    bottom+=(wt*lo).lower()
            vals.append(((bottom-back).lower(),(top-cost).upper()))
    return min(z[0] for z in vals),min(z[1] for z in vals)
def main():
    base=(p.D(.003),p.U(.0035),p.tolo(p.m-p.upper)-.000001,p.tohi(p.m-p.margin)+.000001,-.35,.35)
    cap=A('.001674');stack=[base];cnt=0;uses=0;top=-1.
    while stack:
        cell=stack.pop();_,a=p.at(cell)
        if a>=cap:
            _,b=hist(cell)
            if b<cap:uses+=1
            a=min(a,b)
        if a<cap:
            cnt+=1;top=max(top,float(a.upper()));continue
        fl,fu,rl,ru,tl,tu=cell
        scores=[(fu-fl)*9/max(.009,math.sqrt(fu)),(ru-rl)*max(.009,3*fu),tu-tl];k=2*scores.index(max(scores));c=(cell[k]+cell[k+1])/2
        if cell[k+1]-cell[k]<1e-9:raise ArithmeticError((cell,a))
        left=list(cell);right=list(cell);left[k+1]=c;right[k]=c;stack.extend((left,right))
    assert cnt==1450 and uses==746 and top<float(cap.lower())
    print('outward arithmetic bridge cells',cnt,'histogram gated',uses,'upper',top)
    cell=(.0035,.0035,1.398,1.398,.062,.062)
    lo1,hi1=p.at(cell);lo2,hi2=hist(cell);threshold=A('.0006')
    print('actual shifted cap',threshold,'min lower',min(lo1,lo2),'min upper',min(hi1,hi2))
    assert min(lo1,lo2)>threshold
if __name__=='__main__':main()
