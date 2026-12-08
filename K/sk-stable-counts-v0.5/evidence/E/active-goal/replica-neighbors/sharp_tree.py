"""Refine the variance tilt in the missing-Laplace class of the recovered-reference tree."""
from certify import *
import importlib.util
from math import comb
sx=importlib.util.spec_from_file_location('weakdecode',D/'energy-neighbors'/'certify.py');weak=importlib.util.module_from_spec(sx);sx.loader.exec_module(weak)
e='.760';B,qs,cs=path(e);Q=qs[-1];k=8;b=B/8;b0=B-k*b
L=A('.211447');f=A('.0002521662');z=A('.0008504641')
K=A('2.001');theta=A('.03621');p0=A('.000340615')
g=2*(f-f*f/L)
assert k*f<1-Q and 2*f<(1-Q)/2 and f<L
assert abs(b0)<A('1e-27')
raw=rec(e,True,710,z,b,k)-k*f*z.log()-2*comb(k,2)*g*b*b*(1-g-Q)
raw+=k*(f*(f/L).log()-f+(2*b*K+1/(2*(1-f/L)))*f*f/L)
dec=weak.compute(['.760','5.30544','.351002','.537821','.03621','.000340615','.50509','2.095','.35869255451929','1.67567610569261'],A('.025280199257'))
m=2*A(e);d=2-m;u=A('.2789214');ell=A('1.3803347');s=A('.7965575')
gam=-u*u/(2*(1+u)*d);prec=1-2*gam;rt=prec.sqrt();t=ell/rt
baseline=(2*cdf(t)).log()-prec.log()/2+ell*ell/(2*prec)+m*m/4-ell*m-gam*(m*m+d*(1+u))-(u.log1p()-u+u*u/2)/2
def lap(j):
    v=-2*b*j
    return (v*ell/prec+v*v/(2*prec)).exp()*cdf(t+v/rt)/cdf(t)
coef=A(1);ser=A(0)
for j in range(18):
    ser+=coef*lap(j);coef*=-s/(j+1)
    if j==16:save=ser.upper()
assert ser>0
small=baseline+ser.lower().union(save).log()+L*s
cross=4*K*k*b*theta*p0*f/L;rich=raw-dec['credit']+cross
result=max(small.upper(),dec['rare'].upper(),rich.upper())
print('bare eight-auxiliary upper',raw.upper(),'deficient Laplace',small.upper(),'weak deficient',dec['rare'].upper())
print('tree debit',dec['credit'],'cross',cross,'rich lower, upper',rich.lower(),rich.upper(),'overall',result)
assert result<A('.02523601') and max(rich.lower(),small.lower(),dec['rare'].lower())>A('.0252355')
assert max(dec['rare'].upper(),small.upper())<rich.lower()
print('same trial rejects a .0252355 ceiling')
