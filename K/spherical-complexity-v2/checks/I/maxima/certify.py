"""Arb enclosures for the local maximum interval and the radial subfamily."""
from fractions import Fraction
from flint import arb, ctx

ctx.prec = 224
p = 6
c = arb(7) / 10
b = 1 - c
g = (c / 2).sqrt()
h = (p-2)*g
A = 2*c + p*b
B = 2*c + p*(p-1)*b
s = p*b/A
V = A+B
tau2 = 1-A**2/V
r_edge = 2*B.sqrt()
a_cut = 2-s
origin = (1+(B/A).log())/2

def enclose_zero(f, lower, upper):
    lo, hi = Fraction(lower), Fraction(upper)
    def val(q):
        return f(arb(q.numerator)/q.denominator)
    sign = 1 if val(lo)<0 else -1
    assert sign*val(lo)<0<sign*val(hi)
    for _ in range(153):
        mid = (lo+hi)/2
        y = sign*val(mid)
        if y<0:
            lo = mid
        elif y>0:
            hi = mid
        else:
            break
    left = arb(lo.numerator)/lo.denominator
    right = arb(hi.numerator)/hi.denominator
    return left.union(right)

def radial_outside(r):
    x = r/B.sqrt()
    assert x>2
    u = 2/(x+(x*x-4).sqrt())
    return origin+u*u/2-u.log()-r*r/(2*V)

def face_a(e):
    return (p*e-r_edge)/h

def schur(a):
    u = (2-a)/s
    assert 0<u<1
    return -u.log()/2+u-u*u/4-arb(3)/4

def schur_slope(a):
    u = (2-a)/s
    assert 0<u<1
    return (1-u)**2/(2*s*u)

def face_derivative(e):
    a = face_a(e)
    return (g*e-a/2)/b - h/B.sqrt()

def marked_optimum_interior(e):
    # Here the unconstrained optimizer is strictly within the maximum half-line.
    def slope(a):
        x = (p*e-h*a)/B.sqrt()
        assert x>2
        u = 2/(x+(x*x-4).sqrt())
        return (g*e-a/2)/b-h*u/B.sqrt()-schur_slope(a)
    a = enclose_zero(slope, '1.5495', '1.5497')
    x = (p*e-h*a)/B.sqrt()
    assert x>2 and a<face_a(e)
    u = 2/(x+(x*x-4).sqrt())
    return origin+u*u/2-u.log()-a*a/4-(e-g*a)**2/(2*b)-schur(a)

e_on = (r_edge+h*a_cut)/p
e_center = A*r_edge/V
i_edge = origin+arb(1)/2-r_edge**2/(2*V)
annealed_zero = e_center+(2*tau2*i_edge).sqrt()
marked_zero = enclose_zero(marked_optimum_interior,'1.68728','1.68730')
exit_ann = enclose_zero(face_derivative,'1.68','1.70')
exit_mark = enclose_zero(lambda e:face_derivative(e)-schur_slope(face_a(e)),'1.67','1.68')
radial_end = enclose_zero(lambda e:radial_outside(V*e/A),'1.57','1.60')
ground_low = arb('1.68715113483402292488896463202013')
ground_high = arb('1.68715113483402292488896463202015')
assert face_derivative(e_on)>0 and i_edge-(e_on-e_center)**2/(2*tau2)>0
assert e_center<radial_end<e_on<exit_mark<ground_low<ground_high<marked_zero<annealed_zero<exit_ann
for name, v in (('radial_lower_endpoint',e_center),('radial_upper_endpoint',radial_end),
                ('Schur_onset',e_on),('Schur_face_exit',exit_mark),('Schur_zero',marked_zero),
                ('annealed_zero',annealed_zero),('annealed_face_exit',exit_ann),
                ('max_cubic',(p/(h*s))**3/6)):
    print(name,v.str(32))

# Every shifted comparison calls the same threshold test.
def brackets(x, a, b):
    return arb(a)<x<arb(b)
assert brackets(e_on,'1.64192','1.64193') and not brackets(e_on,'1.64193','1.64194')
assert brackets(annealed_zero,'1.68966371828','1.68966371829')
assert not brackets(annealed_zero,'1.68966396791','1.68966396792')
assert brackets(marked_zero,'1.68728737372','1.68728737374')
assert not brackets(marked_zero,'1.68715113483','1.68715113484')
for e in ('1.55794243867969931','1.56','1.57','1.60','1.63','1.66'):
    val = radial_outside(arb(e)*V/A)
    assert val>0 if arb(e)<radial_end else val<0
    print('radial subfamily',e,val.str(24))
gain = schur(face_a(arb('1.66')))
assert brackets(gain,'.0000960209','.0000960210') and not brackets(gain,'.0000960210','.0000960211')
print('threshold controls rejected changed onset, wrong two zeros, and shifted 1.66 gap')
