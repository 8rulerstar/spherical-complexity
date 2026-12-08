"""Global outward bound on conditional Rayleigh-gated pair excess over A,C,q."""
from pathlib import Path
from flint import arb as A,ctx
import sys, math
ctx.prec=88
here=Path(__file__).parent
import json
cfg=json.loads((here/'law.json').read_text());v=A(cfg['vlo']).union(A(cfg['vhi']));r=v.sqrt();m=2*A(cfg['e']);a=A(cfg['a']);b=A(cfg['b'])
clipped=[tuple(map(A,s.split())) for s in (here/"clipped.txt").read_text().splitlines()]
def bound(q,x,y,grad=False):
    Q=1-q*q;K=x*x/Q;B=y+q*K;L=1-K;S=L*L+B*B
    mean=m*K+2*r*x*(B-q)/Q
    weights=[(1+q)/2,(1-q)/2]
    ent=-sum(z*z.log() for z in weights)-A(2).log()
    T=-v*q*q+m*r*q*x+v*q*y;H=v*(1+q*q)*x*x
    base=ent-Q.log()/2+T/Q+H/(2*Q**2)
    if not grad:
        if S>0:return base+a*a/2-(mean-a)**2/(2*S)
        if S.upper()>0:
            dist=max(A(0),abs(mean-a).lower())
            return base+a*a/2-dist**2/(2*S.upper())
        return base+a*a/2
    if not S>0:return None
    parts=[]
    for j,(dq,dx,dy) in enumerate([(1,0,0),(0,1,0),(0,0,1)]):
        DQ=-2*q*dq;dK=(2*x*dx-K*DQ)/Q
        dB=dy+q*dK+dq*K;dS=-2*L*dK+2*B*dB
        dmu=m*dK+2*r*((dx*(B-q)+x*(dB-dq))/Q-x*(B-q)*DQ/Q**2)
        dT=-2*v*q*dq+m*r*(dq*x+q*dx)+v*(dq*y+q*dy)
        dH=2*v*q*dq*x*x+2*v*(1+q*q)*x*dx
        db=-dq*(weights[0]/weights[1]).log()/2-DQ/(2*Q)+dT/Q-T*DQ/Q**2+dH/(2*Q**2)-H*DQ/Q**3
        parts.append(db-(mean-a)*dmu/S+(mean-a)**2*dS/(2*S**2))
    return parts
def load_bank(keys):
    total=[(A(0),A(0),A(0),A(0))]
    for key in keys:
        rows=(here/f'planes-{key}.txt').read_text().splitlines()
        lb=(here/f'integrals-{key}.txt').read_text().splitlines()
        assert len(rows)==len(lb) and rows
        for i,(p,z) in enumerate(zip(rows,lb)):
            t=p.split();isd,lo1,h1,lo2,h2=z.split()
            assert int(isd)==i
            total.append((A(t[-4]),A(t[-3]),A(h1),A(h2)))
    return list({tuple(map(str,r)):r for r in total}.values())
def check(qmin,qmax,keys,threshold,limit=100000,lower="1.514"):
    gap=m-A(lower)
    bank=load_bank(keys)
    # mid/radius data are exact binary dyadics in A,C; q endpoints input as exact decimal balls.
    todo=[(qmin,qmax,-1.,1.,-1.,1.,0)]; leaves=0;popped=0;maxdepth=0
    while todo:
        l,h,p,u,t,w,depth=todo.pop()
        popped+=1;maxdepth=max(maxdepth,depth)
        assert popped<=limit,(popped,depth)
        q=A(l).union(A(h));x=A(p).union(A(u));y=A(t).union(A(w));Q=1-q*q
        K=x*x/Q;B=y+q*K
        signweight=(1-q)/2
        if any(x < -2*A(".7")/r*(t*signweight+c) or x > 2*A(".7")/r*(c+t-t*signweight) for t,c in clipped):
            leaves+=1;continue
        if K>1 or abs(B)>1-K or x>(m-b)*(1-q)/r or x<-(m-b)*(1+q)/r:
            leaves+=1;continue
        z0=q.mid();x0=x.mid();y0=y.mid();f0=bound(z0,x0,y0);f=bound(q,x,y)
        d=bound(q,x,y,True)
        ss=(1-K)*(1-K)+B*B
        mu=m*K+2*r*x*(B-q)/Q
        if ss>0:
            dm=r*q*x/Q-(mu-a)*K/ss
            loss=gap*max(A(0),-dm.lower())
        else:
            # Bound the numerator directly over every translated mean.
            errm=(m-A(lower))*abs(K)
            dist=max(A(0),(abs(mu-a)-errm).lower())
            f=bound(q,x,y)
            emax=max(A(0),(-r*q*x/Q).upper())*gap
            if ss.upper()>0:
                d0=max(A(0),abs(mu-a).lower())
                f+=(d0*d0-dist*dist)/(2*ss.upper())
            loss=emax
        ok=False
        for X,Y,vp,vm in bank:
            b0=(vp+vm+z0*(vp-vm))/2-X*x0-Y*y0
            if f0+b0>threshold:continue
            raw=f+(vp+vm+q*(vp-vm))/2-X*x-Y*y
            if raw+loss<threshold:
                ok=True;break
            if d is not None:
                z=f0+b0+abs(d[0]+(vp-vm)/2)*q.rad()+abs(d[1]-X)*x.rad()+abs(d[2]-Y)*y.rad()
                if z+loss<threshold:
                    ok=True;break
        if ok:
            leaves+=1;continue
        widths=[(float(h)-float(l))*5,u-p,w-t]
        j=max(range(3),key=lambda i:widths[i])
        if depth>104:
            global witness
            witness=(float(q.mid()),float(x.mid()),float(y.mid()))
            print('undecided',l,h,p,u,t,w,flush=True);return False,leaves,popped,maxdepth
        if j==0:
            from decimal import Decimal
            mid=str((Decimal(l)+Decimal(h))/2)
            todo.extend([(l,mid,p,u,t,w,depth+1),(mid,h,p,u,t,w,depth+1)])
        elif j==1:
            mid=(p+u)/2;todo.extend([(l,h,p,mid,t,w,depth+1),(l,h,mid,u,t,w,depth+1)])
        else:
            mid=(t+w)/2;todo.extend([(l,h,p,u,t,mid,depth+1),(l,h,p,u,mid,w,depth+1)])
    return True,leaves,popped,maxdepth
if __name__=='__main__':
    from decimal import Decimal as D
    for fn in sys.argv[1:]:
        t=Path(fn).read_text().split()
        ans=check(t[1],t[2],t[6:],A('-1e-10'),1000000)
        assert ans[0],(t,ans)
        print(t[1],t[2],*ans[1:],flush=True)
