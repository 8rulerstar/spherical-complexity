"""Outward enclosures for a compact quartic distribution and Gaussian CDF table."""
import numpy as np
from decimal import Decimal
from flint import arb as A,ctx
ctx.prec=90

def down(x):
    return np.nextafter(float(x.lower()),-np.inf)
def up(x):
    return np.nextafter(float(x.upper()),np.inf)

def make():
    # Exact decimal locations, fine near the hard cutoff.
    ticks=sorted(set(range(55,855,2))|set(range(855,4056,10))|
                 set(range(4055,8501,35))|{8500})
    ticks=sorted([527]+[x*10 for x in ticks if x*10>527]);assert ticks[0]==527 and ticks[-1]==85000
    l=A('.24065212115793').union(A('.24065212115800'))
    m,v,b=A('1.514'),A('.55089'),A('.0527')
    def pot(x):
        t=(x-m)/A('.7')
        return -(x-m/2)**2/2+(((A('-.01485')*t+A('.08322'))*t+A('-.124987897809'))*t+l)*t
    vals=[];nodes=[A(i)/10000 for i in ticks]
    for x,y in zip(nodes,nodes[1:]):
        mid=(x+y)/2;half=(y-x)/2
        # Use an interval Taylor remainder of order two for midpoint quadrature.
        vbox=x.union(y)
        t=(vbox-m)/A('.7')
        d1=-(vbox-m/2)+(l+2*A('-.124987897809')*t+3*A('.08322')*t*t+4*A('-.01485')*(t*t*t))/A('.7')
        d2=-1+(2*A('-.124987897809')+6*A('.08322')*t+12*A('-.01485')*t*t)/A('.7')**2
        d2bound=abs((d1*d1+d2)*pot(vbox).exp()).upper()
        approx=pot(mid).exp()*2*half
        err=d2bound*half**3/3
        vals.append(approx+A(0,err))
    total=sum(vals,A(0)); assert total>0
    lo=np.array([max(0.,down(val/total)) for val in vals])
    hi=np.array([up(val/total) for val in vals])
    print('histogram mass uncertainty',lo.sum(),hi.sum())
    assert lo.sum()<1<hi.sum() and hi.sum()-lo.sum()<.0003
    k=1000
    grid=np.arange(-10500,10501,dtype=int)
    Phi=[(-A(int(i))/(k*A(2).sqrt())).erfc()/2 for i in grid]
    cp=np.array([up(z) for z in Phi]); cm=np.array([down(z) for z in Phi])
    np.savez('hist757.npz',hx=np.array(ticks[:-1])/10000,hy=np.array(ticks[1:])/10000,
             ml=lo,mh=hi,cp=cp,cm=cm)
    print('bins',len(lo),'mass sum between',lo.sum(),hi.sum(),'normal grid',len(grid))
if __name__=='__main__':make()
