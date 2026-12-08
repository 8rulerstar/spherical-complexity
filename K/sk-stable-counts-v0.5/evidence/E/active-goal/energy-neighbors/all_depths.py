"""Directed elementary inequalities in the uniform finite-temperature entropy debit."""
from flint import arb as A, ctx
from math import exp, log

ctx.prec=128
K,a,b,theta = map(A,('2.01','.25','5','.04'))
p0=(-A(24)).exp()
assert a+K*K/b+b*theta < A('1.30')
assert 64*K*K*theta/a**2+1 < 168
assert a**2/(128*K*K)>48*p0
assert 168*p0*(1+48)<A('.000001')
assert 2*(b+K*p0)<12

def uniform_debit(threshold):
    # Coefficient of p, with the nonnegative beta contribution dropped.
    return theta*24-168*p0*(1+48)>A(threshold)

assert uniform_debit('.9') and not uniform_debit('.97')
print('certified field budget',a+K*K/b+b*theta,'error coefficient',64*K*K*theta/a**2+1)
print('debit per p lower',theta*24-168*p0*(1+48),'shifted .97 fails on same test')
for beta in (0., .7, 5.24, 14.208793822):
    p=exp(-24-12*beta)
    err=(64*2.01**2*.04/.25**2)*p*p+exp(-.25**2/(128*2.01**2*p))
    def entropy(x):
        import math
        return -x*log(x)-(1-x)*math.log1p(-x) if x else 0.
    gain=.04*(entropy(p)-2*beta*p*(5+2.01*p))-entropy(err)
    assert gain/p>.9
    print('real binary entropy beta',beta,'debit per p',gain/p)
