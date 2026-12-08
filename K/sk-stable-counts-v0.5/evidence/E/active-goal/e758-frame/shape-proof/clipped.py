"""Directed expectations for bounded clipped-field comparison functions."""
from single import *
from decimal import Decimal as D
def call(t):
    l,T,z0,v,_,_=checked();left=m+sc*t
    n,j=20,31;w=(L-left)/j;R=w;zz=A(0);err=A(0)
    for k in range(j):
        mid=left+(k+A('.5'))*w;zzc=Z(mid+A(0,(w/2+R).upper()),A(0,R.upper()))
        sup=power(zzc,l).real.exp().upper()*(1+abs((zzc-m)/sc-t).upper())
        err+=w*sup/((2*n+1)*comb(2*n,n)**2)
        for pt,wt in quad(n):
            x=mid+pt*w/2;zz+=power(x,l).exp()*wt*w/2*((x-m)/sc-t)
    return (zz+A(0,err.upper()))/z0
if __name__=='__main__':
    for z in range(-8,14):
        t=D(z)/4;c=call(A(str(t)))
        h=D(int((c.upper()*10**11).ceil().unique_fmpz())).scaleb(-11)
        print(t,h)
