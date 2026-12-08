"""Arb certificates specific to maxima and minima at the positive-energy test points."""
from flint import arb as R, ctx
ctx.prec = 170
p = 6
c = R(7)/10
b = (c/2).sqrt()
A = 2*c+p*(1-c)
B = 2*c+p*(p-1)*(1-c)
s = p*(1-c)/A
strong = 1/(2*(1-c))-(p-2)**2*b*b/(2*B)
assert strong > 0

def penalty(a):
    z=(2-a)/s
    if z>=1:
        return R(0), R(0)
    assert z>0 and z<1
    return -z.log()/2+z-z*z/4-R(3)/4, ((1/z+z)/2-1)/s

for text in ('1.60','1.63','1.66'):
    E=R(text)
    edge=(p*E-2*B.sqrt())/((p-2)*b)
    min_edge=(p*E+2*B.sqrt())/((p-2)*b)
    assert min_edge>2
    upper=(1+(B/A).log())/2 + R(1)/2 - edge**2/4 -(E-b*edge)**2/(2*(1-c))
    debit, deriv=penalty(edge)
    slope=-edge/2 + b*(E-b*edge)/(1-c) - (p-2)*b/B.sqrt()
    assert slope-deriv>0
    print('E', text, 'maximum-domain endpoint', edge.str(16), 'annealed maxima',upper.str(19),
          'conditioned maxima', (upper-debit).str(19), 'endpoint derivative', (slope-deriv).str(12),
          'minimum-domain inf(a)', min_edge.str(12))
    if text=='1.66':
        def test(loss):
            return debit>R(loss)
        assert test('.000095') and not test('.000097')
    else:
        assert debit==0
print('sphere-max cap comparison .000095 passes and .000097 fails at E=1.66')
a0=2-s
Emax=(2*B.sqrt()+(p-2)*b*a0)/p
slope=-a0/2+b*(Emax-b*a0)/(1-c)-(p-2)*b/B.sqrt()
coef=(p/((p-2)*b))**3/(6*s**3)
assert slope>R('.108') and R('15.26345')<coef<R('15.26346')
assert not R('15.26346')<coef<R('15.26347')
print('maxima transition',Emax.str(25),'one-sided endpoint slope',slope.str(18),'cubic loss coefficient',coef.str(25))
