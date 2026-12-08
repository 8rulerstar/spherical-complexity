"""Outward log-normalizers for entropy supporting planes with a compact quartic base."""
from pathlib import Path
from math import comb
from decimal import Decimal
from flint import arb as A,ctx
import sys
from single import checked,cfg,e,b,L,m,sc as scale,coeffs,DM
ctx.prec=122
here=Path(__file__).parent
def enclose(c,d,k,n):
    """Full tensor Gauss evaluation and a cellwise iterated Cauchy error, in T coordinates."""
    lo=(b-m)/scale;hi=(L-m)/scale;w=(hi-lo)/k
    R=w;h=w/2
    pts=[A.legendre_p_root(n,i,weight=True) for i in range(n)]
    nodes=[];wt=[];centers=[]
    def p(t):
        value=A(0)
        for z in reversed(c):value=z+t*value
        return value
    for j in range(k):
        cc=lo+(j+A('.5'))*w
        jet=[sum((comb(i,k)*c[i]*cc**(i-k) for i in range(k,len(c))),A(0)) for k in range(len(c))]
        dp=jet[1]
        def rest(rad):return sum((abs(jet[k])*rad**k for k in range(2,len(jet))),A(0))
        centers.append((cc,p(cc),dp,rest(h),rest(h+R)))
        for t,v0 in pts:
            x=cc+t*h
            nodes.append(x);wt.append(h*v0*p(x).exp())
    # Use symmetry of the two domains both for the approximation and the error.
    z=A(0)
    for i,(x,weight) in enumerate(zip(nodes,wt)):
        sc=d*x
        z+=weight*(weight*(sc*x).exp()+2*sum((wt[j]*(sc*nodes[j]).exp() for j in range(i)),A(0)))
    err=A(0)
    for x,px,dx,sx,ex in centers:
        for y,py,dy,sy,ey in centers:
            base=px+py+d*x*y
            # Complex disc for x; real segment for y.
            up=base+abs(dx+d*y)*(h+R)+abs(dy+d*x)*h+ex+sy+abs(d)*h*(h+R)
            err+=up.exp()
    err*=2*w*w*(w/R)**(2*n)/((2*n+1)*comb(2*n,n)**2)
    assert z>err
    return z+A(0,err.upper())

def main(args):
    q=args[0];l,T,z,v,J,cv=checked();alpha=scale/v.sqrt()
    normal=z/scale;orig=[l,*coeffs,*([A(0)]*(DM-1-len(coeffs)))]
    bank=(here/f'planes-{q}.txt').read_text().splitlines()
    begin=int(args[1]) if len(args)>1 else 0
    end=int(args[2]) if len(args)>2 else len(bank)
    for index in range(begin,end):
        strings=bank[index].split();t=list(map(A,strings[2:2+DM+2]))
        center=2*sum((t[i]*T[i+1] for i in range(DM)),A(0))
        logs=[]
        for sg in [1,-1]:
            cp=[-(m-e)**2/2,*[z+t[i] for i,z in enumerate(orig)]]
            cp[1]+=-(m-e)*scale+sg*t[-2]*alpha/2
            cp[2]-=scale**2/2
            d=sg*t[-1]*alpha**2
            success=False
            # Accept a direct grid for mild planes, fall back to local dyadic cells.
            for k,n in [(21,18),(29,23)]:
                try:
                    z=enclose(cp,d,k,n)
                    lg=z.log()-2*normal.log()-center
                    if lg.rad()<A('2e-7'):success=True;break
                except AssertionError:pass
            if not success:
                from adaptive import kernel
                guide=A(strings[-2 if sg>0 else -1])+2*normal.log()+center
                z,count=kernel(cp,d,(b-m)/scale,(L-m)/scale,guide)
                lg=z.log()-2*normal.log()-center
                success=lg.rad()<A('5e-7')
            assert success,(index,sg)
            logs.append(lg)
        # Save outward decimal upper and lower bounds for exact reload.
        def bounds(x):
            return [Decimal(int((x.lower()*10**12).floor().unique_fmpz())).scaleb(-12), Decimal(int((x.upper()*10**12).ceil().unique_fmpz())).scaleb(-12)]
        print(index,*(f'{d:.12f}' for z in logs for d in bounds(z)),flush=True)
if __name__=='__main__':main(sys.argv[1:])
