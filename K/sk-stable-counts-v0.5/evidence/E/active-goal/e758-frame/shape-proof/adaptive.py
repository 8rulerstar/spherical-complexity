"""Adaptive tensor Gauss upper and lower enclosure of a positive polynomial kernel."""
from math import comb
from functools import lru_cache
from flint import arb as A
@lru_cache(None)
def gauss(n):return [A.legendre_p_root(n,i,weight=True) for i in range(n)]
def kernel(c,d,lo,hi,logreference,n=12):
    points=gauss(n)
    threshold=(logreference-A(26)).exp()/(hi-lo)**2
    factor=A(1)/((2*n+1)*comb(2*n,n)**2)
    def polynomial(x):
        s=A(0)
        for z in reversed(c):s=z+x*s
        return s
    @lru_cache(None)
    def cell(j,k):
        w=(hi-lo)/2**j;h=w/2;x=lo+(A(k)+A('.5'))*w
        jet=[sum((comb(i,r)*c[i]*x**(i-r) for i in range(r,len(c))),A(0)) for r in range(len(c))]
        def rest(t):return sum((abs(jet[r])*t**r for r in range(2,len(c))),A(0))
        return x,h,jet[0],jet[1],rest(h),rest(3*h)
    @lru_cache(None)
    def nodes(j,k):
        x,h,*_=cell(j,k)
        val=[(x+h*t,h*wt) for t,wt in points]
        return [(xx,weight*polynomial(xx).exp()) for xx,weight in val]
    level=3;todo=[(level,i,level,j) for i in range(2**level) for j in range(2**level)]
    total=A(0);err=A(0);count=0
    while todo:
        j,k,r,s=todo.pop();count+=1
        if count>500000:raise ArithmeticError('adaptive cell budget')
        x,h,px,dx,sx,ex=cell(j,k);y,t,py,dy,sy,ey=cell(r,s);area=4*h*t
        base=px+py+d*x*y;X=abs(dx+d*y)*h;Y=abs(dy+d*x)*t;D=abs(d)*h*t
        local=(base+X+Y+sx+sy+D).exp()
        if local<threshold:
            err+=area*local;continue
        ux=(base+3*X+Y+ex+sy+3*D).exp()*factor
        uy=(base+X+3*Y+sx+ey+3*D).exp()*factor
        if ux+uy < threshold:
            zz=A(0)
            for xx,ww in nodes(j,k):
                zz+=ww*sum((w2*(d*xx*yy).exp() for yy,w2 in nodes(r,s)),A(0))
            total+=zz;err+=area*(ux+uy);continue
        if ux>uy:
            todo.extend([(j+1,2*k,r,s),(j+1,2*k+1,r,s)])
        else:todo.extend([(j,k,r+1,2*s),(j,k,r+1,2*s+1)])
    return total+A(0,err.upper()),count
