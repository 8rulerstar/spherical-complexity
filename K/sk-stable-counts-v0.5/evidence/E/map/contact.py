"""Outward parametric Krawczyk enclosure and curvature of the interior saddle."""
from pathlib import Path
from functools import lru_cache
from fractions import Fraction as F
import csv,sys
import numpy as np
from flint import arb_mat
from cover import A,S,ctx,entropy,ball,EL,EH,LEFT,RIGHT,one,proposal,P
from verify import orth,normal,cdf
ctx.prec=135;ctx.cap=4
def radius(r):return (-r).union(r)
def fr(a):return F(str(a))
def vec(v):return arb_mat([[x] for x in v])
def scal(i,n):return A(i)/n

@lru_cache(maxsize=12000)
def t_exact(e):
    m=2*ball(e);v=2-m
    tol=A('4e-13');guess=A(one(float(e))[-2])
    lo=(guess-tol).lower();hi=(guess+tol).upper()
    def eq(t):
        s=normal(t)/cdf(t);u=t+s
        return (1-s*u)/(u*u)-v/(m*m)
    assert eq(lo)>0>eq(hi)
    for k in range(48):
        mid=(lo+hi)/2;d=eq(mid)
        if d<0:hi=mid
        elif d>0:lo=mid
        else:break
    return lo.union(hi)
def single(el,eh):
    m=2*ball(el).union(ball(eh));v=2-m
    t=t_exact(el).union(t_exact(eh))
    s0=normal(t)/cdf(t)
    b=(t+s0)/m;l=t*b-m/2;g=(1-b*b)/2
    rate=(2*cdf(t)).log()-b.log()+(1-t*s0-v)/2-m*m/4
    return l,g,rate

def variable(x,d,k):return S([x,1] if d else [x],prec=k)
def block(a,r,l,g,k):
    u=1+r;v=1-r;vp=u/(1-2*g*u);vm=v/(1-2*g*v)
    sig=((vp+vm)/2).sqrt();rr=(vp-vm)/(vp+vm);h=a/u+l
    mu=h*vp;t=mu/sig;prob=orth(t,rr,k)
    J=-a*a/u-((1-2*g*u)*(1-2*g*v)).log()/2+h*h*vp+prob.log()
    pt=2*normal(t)*cdf(t*((1-rr)/(1+rr)).sqrt())/prob
    pr=(-(t*t)/(1+rr)).exp()/(2*A.pi()*(1-rr*rr).sqrt()*prob)
    mean=mu+vp*pt/(2*sig)
    ds=vp*vp+vm*vm
    dt=2*mu*vp/sig-t*ds/(2*sig*sig)
    dr=2*(vp*vp-vm*vm-rr*ds)/(vp+vm)
    second=mu*mu+sig*sig+(pt*dt+pr*dr)/2
    return J,mean,second

def rates(x,q,e,axis=-1):
    k=3 if axis==4 else (1 if axis<0 else 2)
    a,b,l,g=[variable(y,idx==axis,k) for idx,y in enumerate(x)]
    q=variable(q,axis==4,k)
    jp,mp,sp=block(a,q,l,g,k);jm,mm,sm=block(b,-q,l,g,k)
    w=(1+q)/2;v=1-w;M=4*e*e+2-2*e
    value=A(2).log()+entropy(w)-(a*a+b*b)/2+w*jp+v*jm-4*e*l-2*M*g
    grad=[mp-2*a,mm-2*b,2*(w*mp+v*mm)-4*e,2*(w*sp+v*sm)-2*M]
    return value,grad

def Hess(x,q,e):
    data=[rates(x,q,e,k) for k in range(5)]
    Axx=arb_mat([[data[j][1][i][1] for j in range(4)] for i in range(4)])
    dq=vec([r[1] for r in data[4][1]])
    return Axx,dq,2*data[4][0][2],data[4][0][1]

def enclose(el,eh,ql,qh,full=True,tiny=False):
    em=(el+eh)/2;qm=(ql+qh)/2
    e0=ball(em);q0=ball(qm)
    er=ball(eh-el)/2;qr=ball(qh-ql)/2
    e=e0+radius(er);q=q0+radius(qr)
    x0=[A(y) for y in proposal(em,qm)]
    H0,hq0,_,_=Hess(x0,q0,e0)
    Pmat=arb_mat(np.linalg.inv(np.array([[float(H0[i,j].mid()) for j in range(4)] for i in range(4)])).tolist())
    gs=rates(x0,q0,e0)[1]
    G=vec([z[0] for z in gs])
    Ge=vec([0,0,-4,4-16*e])
    res=Pmat*G
    # Refine the floating trial with the midpoint correction. All enclosures below
    # are recomputed at this refined, fixed trial.
    x0=[(x0[i]-res[i,0]).mid() for i in range(4)]
    G=vec([u[0] for u in rates(x0,q0,e0)[1]])
    res=Pmat*G
    dq=Pmat*hq0;de=Pmat*Ge
    # A common floor also handles a component whose slope vanishes in a box.
    raw=[abs(dq[i,0])*qr+abs(de[i,0])*er for i in range(4)]
    floor=(max(float(v.upper()) for v in raw)*.10+1.e-20) if not tiny else 1e-17
    rr=[(2*r+floor).upper() for r in raw]
    x=[x0[i]+radius(rr[i]) for i in range(4)]
    H,hq,hqq,qq=Hess(x,q,e)
    E=arb_mat(np.eye(4,dtype=int).tolist())-Pmat*H
    deriv=Pmat*hq
    for i in range(4):
        err=abs(res[i,0])+abs(deriv[i,0])*qr+abs(de[i,0])*er+sum(abs(E[i,j])*rr[j] for j in range(4))
        if not err < rr[i]:raise ArithmeticError('parametric contraction')
    assert x[3]<0
    l,g,j=single(el,eh)
    e_deriv=4*(l-x[2])+2*(8*e-2)*(g-x[3])
    if not e_deriv>0:raise ArithmeticError('energy monotonicity')
    q_deriv2=hqq-(hq.transpose()*H.solve(hq))[0,0] if full else A(0)
    if full and not q_deriv2< A('-.09'):raise ArithmeticError('reduced q concavity')
    return e_deriv,q_deriv2,qq,x

def lower_at(e,q):
    _,_,slope,x=enclose(e,e,q,q,tiny=True)
    rate=rates(x,ball(q),ball(e))[0][0]-2*single(e,e)[2]
    return rate,slope
def main():
    rec=[]
    def cover(el,eh,ql,qh,full,depth=0):
        try:d,c,_,_=enclose(el,eh,ql,qh,full)
        except (ArithmeticError,ValueError,ZeroDivisionError):
            if depth>=18:raise
            if qh-ql>eh-el:
                mid=(ql+qh)/2;cover(el,eh,ql,mid,full,depth+1);cover(el,eh,mid,qh,full,depth+1)
            else:
                mid=(el+eh)/2;cover(el,mid,ql,qh,full,depth+1);cover(mid,eh,ql,qh,full,depth+1)
            return
        rec.append((el,eh,ql,qh,float(d.lower()),float(c.upper())))
    cover(EL,EH,LEFT,RIGHT,True)
    num=len(rec)
    assert sum((b-a)*(r-l) for a,b,l,r,*other in rec)==(EH-EL)*(RIGHT-LEFT)
    _,_,dl,_=enclose(EL,EH,LEFT,LEFT);_,_,dr,_=enclose(EL,EH,RIGHT,RIGHT)
    assert dl>0>dr
    print('local boxes',num,'energy derivative lower',min(r[4] for r in rec),'q Hessian upper',max(r[5] for r in rec),'boundary derivatives',dl,dr,flush=True)
    q0=fr('.747551290266')
    for ee in ['.74564467728126','.74564467728129']:
        e=fr(ee);value,slope=lower_at(e,q0)
        # Upper envelope at any interior maximum under curvature <=-.09.
        up=value+slope*slope/(2*A('.09'))
        print('profile bracket',ee,value,up,'q gradient',slope,flush=True)
        if ee.endswith('126'): assert up<0
        else: assert value>0
    # Isolate a sharp interval for q at crossing from its stationarity.
    l,r=fr('.74564467728126'),fr('.74564467728129')
    gr=[]
    for q in (fr('.747551290263'),fr('.747551290269')):
        values=[]
        for i in range(64):
            _,_,dq,_=enclose(l+(r-l)*i/64,l+(r-l)*(i+1)/64,q,q,tiny=True)
            values.append(dq)
        gr.append(min(v.lower() for v in values).union(max(v.upper() for v in values)))
    assert gr[0]>0>gr[1]
    print("contact q in (.747551290263,.747551290269), gradient inward lower bounds",gr[0].lower(),(-gr[1]).lower(),flush=True)
    cover(EH,fr('.75'),q0,q0,False)
    assert sum(b-a for a,b,l,r,*other in rec[num:])==fr('.75')-EH
    print('fixed q',q0,'positive branch',len(rec)-num,'energy derivative lower',min(r[4] for r in rec[num:]),flush=True)
    assert lower_at(EH,q0)[0]>0
    # Reject the same curvature check with an actually false signed bound.
    _,curv,_,_=enclose(fr('.74564467728'),fr('.74564467728'),q0,q0,tiny=True)
    assert curv>A('-.14')
    print('control shifted Hessian upper -.14 FAIL:',curv)
    with (P/'contact-boxes.csv').open('w') as f:
        w=csv.writer(f);w.writerow(('e_lo','e_hi','q_lo','q_hi','derivative_e_lower_display','curvature_q_upper_display'));w.writerows(rec)
if __name__=='__main__':main()
