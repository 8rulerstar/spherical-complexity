"""Outward log-normalizers for entropy supporting planes with a compact quartic base."""
from pathlib import Path
from math import comb
from decimal import Decimal
from flint import arb as A,ctx
import sys
from single import moments
ctx.prec=110
here=Path(__file__).parent
m=A('1.514');e=m/2;scale=A('.7');b=A('.0527');L=A('8.5')
l=A('.24065212115793').union(A('.24065212115800'))
orig=[l,A('-.124987897809'),A('.08322'),A('-.01485')]

def enclose(c,d,k,n):
    """Full tensor Gauss evaluation and a cellwise iterated Cauchy error, in T coordinates."""
    lo=(b-m)/scale;hi=(L-m)/scale;w=(hi-lo)/k
    R=w;h=w/2
    pts=[A.legendre_p_root(n,i,weight=True) for i in range(n)]
    nodes=[];wt=[];centers=[]
    def p(t):return c[0]+t*(c[1]+t*(c[2]+t*(c[3]+t*c[4])))
    for j in range(k):
        cc=lo+(j+A('.5'))*w
        dp=c[1]+cc*(2*c[2]+cc*(3*c[3]+4*cc*c[4]))
        d2=abs(c[2]+cc*(3*c[3]+6*c[4]*cc))
        d3=abs(c[3]+4*c[4]*cc);d4=abs(c[4])
        def rest(h):return h*h*(d2+h*(d3+h*d4))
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
    q=args[0];ss=moments(l,16,48)
    T=[x/ss[0] for x in ss];v=scale**2*T[2];alpha=scale/v.sqrt()
    # x=m+scale*T: the bare normalizer is integrated in T below.
    normal=ss[0]/scale
    bank=(here/f'planes-{q}.txt').read_text().splitlines()
    begin=int(args[1]) if len(args)>1 else 0
    end=int(args[2]) if len(args)>2 else len(bank)
    for index in range(begin,end):
        strings=bank[index].split();t=list(map(A,strings[2:8]))
        center=2*sum((t[i]*T[i+1] for i in range(4)),A(0))
        logs=[]
        for sg in [1,-1]:
            cp=[-(m-e)**2/2,orig[0]+t[0]-(m-e)*scale+sg*t[4]*alpha/2,
                orig[1]+t[1]-scale**2/2,orig[2]+t[2],orig[3]+t[3]]
            d=sg*t[5]*alpha**2
            success=False
            for k,n in [(23,19),(31,23),(40,27),(65,30),(84,35)]:
                try:
                    z=enclose(cp,d,k,n)
                    lg=z.log()-2*normal.log()-center
                    if lg.rad()<A('5e-7'):success=True;break
                except AssertionError:pass
            assert success,(index,sg)
            logs.append(lg)
        # Save outward decimal upper and lower bounds for exact reload.
        def bounds(x):
            return [Decimal(int((x.lower()*10**12).floor().unique_fmpz())).scaleb(-12), Decimal(int((x.upper()*10**12).ceil().unique_fmpz())).scaleb(-12)]
        print(index,*(f'{d:.12f}' for z in logs for d in bounds(z)),flush=True)
if __name__=='__main__':main(sys.argv[1:])
