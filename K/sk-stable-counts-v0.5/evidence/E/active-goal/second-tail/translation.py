"""Directed sign, shift, and slack checks for translating the .7578 degree-six profile."""
from flint import arb as A,ctx
ctx.prec=112
m=A('1.5156');mmin=A('1.514');r=A('.35');b=A('.005')
fmax=A('.003');epsmax=m-mmin
S=A('.001649987291');J=A('.00167852327')
entropy=-fmax*fmax.log()-(1-fmax)*(1-fmax).log()
assert epsmax<A('.001601') and b-epsmax>A('.00339')
assert entropy-(r-epsmax)**2/2<0
slope=(m+mmin)/4
assert slope>A('.75739') and J-S>A('.00002853') and slope>r
for sf in (1,-1):
    x=A('1.21243');f=A('.00242');q=1-2*f;T=A('-.124');v=A('.544702');a=A('-.125739');diff=A('1.399')
    def mean(H,mm,t):return sf*(q*H+2*f*diff*(1+a*(H-mm)/v))+(1-sf*q)*t
    actual=mean(x-epsmax,m-epsmax,T)
    shifted=mean(x,m,T+epsmax)-epsmax
    assert abs(actual-shifted)<A('1e-26')
    # Reverse the sign of the proposed shift inside the same equation.
    assert abs(actual-(mean(x,m,T-epsmax)-epsmax))>A('0.00001')
print('max field translation',epsmax,'margin floor',b-epsmax,'partner baseline cap',S,'single baseline floor',J)
print('minimum single slope',slope,'maximum shift debit coefficient',r,'outside-shift cap',entropy-(r-epsmax)**2/2)
print('signed mean shift identities passed; opposite shift failed for both signs')
