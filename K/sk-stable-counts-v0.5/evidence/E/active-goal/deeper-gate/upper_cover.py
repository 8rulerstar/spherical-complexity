"""Global outward bound on conditional Rayleigh-gated pair excess over A,C,q."""
from pathlib import Path
from flint import arb as A,ctx
import sys, math
ctx.prec=88
here=Path(__file__).parent.parent/"deep-lower"
v=A('.5369999999997').union(A('.5370000000000'));r=v.sqrt();m=A('1.51');a=A('-.139');b=A('.055')
def bound(q,x,y,grad=False):
    Q=1-q*q;K=x*x/Q;B=y+q*K;L=1-K;S=L*L+B*B
    mean=m*K+2*r*x*(B-q)/Q
    weights=[(1+q)/2,(1-q)/2]
    ent=-sum(z*z.log() for z in weights)-A(2).log()
    T=-v*q*q+m*r*q*x+v*q*y;H=v*(1+q*q)*x*x
    base=ent-Q.log()/2+T/Q+H/(2*Q**2)
    if not grad:
        if S>0:return base+a*a/2-(mean-a)**2/(2*S)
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
            total.append((A(t[6]),A(t[7]),A(h1),A(h2)))
    return total
def check(qmin,qmax,keys,threshold,limit=350000,upper_m="1.5108"):
    gap=A(upper_m)-m
    assert gap>=0
    bank=load_bank(keys)
    # mid/radius data are exact binary dyadics in A,C; q endpoints input as exact decimal balls.
    todo=[(qmin,qmax,-1.,1.,-1.,1.,0)]; leaves=0;popped=0;maxdepth=0
    while todo:
        l,h,p,u,t,w,depth=todo.pop()
        popped+=1;maxdepth=max(maxdepth,depth)
        assert popped<=limit,(popped,depth)
        q=A(l).union(A(h));x=A(p).union(A(u));y=A(t).union(A(w));Q=1-q*q
        K=x*x/Q;B=y+q*K
        if K>1 or abs(B)>1-K or x>(m-b)*(1-q)/r or x<-(m-b)*(1+q)/r:
            leaves+=1;continue
        z0=q.mid();x0=x.mid();y0=y.mid();f0=bound(z0,x0,y0);f=bound(q,x,y)
        d=bound(q,x,y,True)
        # F is concave in m, so a tangent at the translated upper endpoint is an upper bound.
        denom=(1-K)*(1-K)+B*B
        dbase=r*q*x/Q
        mean=m*K+2*r*x*(B-q)/Q
        if denom>0:
            dm=dbase-(mean-a)*K/denom
        else:
            # Here raw F already uses Gamma<=a^2/2.
            dm=dbase
        loss=gap*max(A(0),dm.upper())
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
        if depth>70:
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
    from decimal import Decimal
    upper_m=sys.argv[1]
    cutoff=Decimal(sys.argv[2]) if len(sys.argv)>2 else Decimal('.98')
    result=[]
    for file in here.glob('slab-*.log'):
        t=file.read_text().split()
        if t[0]=='PASS' and Decimal(t[1])<cutoff:result.append(t)
    result.sort(key=lambda t:Decimal(t[1]))
    assert Decimal(result[0][1])==Decimal('.04') and Decimal(result[-1][2])==cutoff
    assert all(Decimal(s[2])==Decimal(t[1]) for s,t in zip(result,result[1:]))
    for t in result:
        sub=check(t[1],t[2],t[6:],A('-1e-9'),350000,upper_m)
        if not sub[0]:
            print("uncovered",t[1],t[2],flush=True);continue
        print(t[1],t[2],*sub[1:],flush=True)
