"""One tagged spin and seven field-dependent neighbors on the common rank-one path."""
from certify import *
from math import comb
k=7;e='.760';B,qs,cs=path(e);b=A('.13')*B;b0=B-k*b
assert b0>0
f=A('.0001622714');L=A('.2006809');z=A('.0005667622');K=A('2.001')
g=2*(f-f*f/L);Q=qs[-1]
assert k*f<1-Q and f<L and 2*f<(1-Q)/2
target=rec(e,True,710,z,b,k)-k*f*z.log()-2*k*f*b0*b*(1-f-Q)-2*comb(k,2)*g*b*b*(1-g-Q)
target+=k*(f*(f/L).log()-f+(2*b*K+1/(2*(1-f/L)))*f*f/L)
deficient=poor(e,b,L,A('-.142374'),A('.649489'))
val=max(target.upper(),deficient.upper())
assert val<A('.02527471') and target.lower()>A('.025274') and deficient<A('.0252740')
print('seed plus seven, overall upper',val,'rich upper',target.upper(),'lower',target.lower(),'deficient upper',deficient.upper())
print('actual trial rejects shifted cap .025274')
