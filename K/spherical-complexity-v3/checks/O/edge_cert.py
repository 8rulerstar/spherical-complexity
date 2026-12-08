"""Directed interval checks for the extra sixth-degree field condition."""
from flint import arb, ctx
ctx.prec = 180
def z(x):
    return arb(str(x))
def hull(x,y):
    return z(x).union(z(y))

b=z('.3')
g=z('.35').sqrt()
s=z(9)/16
B=z('10.4')
A=z('3.2')
ac=2-s
beta=(1-s)/s
h=4*g
S=(2*g*B-6*b*h)/(B-b*h*h)
Et=ac/S
Rc=Et+g*ac-4*g
C6=Rc**2/(2*b)*(S/s**2)**6
assert Rc>z('.0419') and C6>1
print('R_contact',Rc.str(31))
print('one-sided sixth-order coefficient',C6.str(31))

# Strong concavity in a from the deterministic semicircle potential.
curv=1/z(2)+g*g/b-h*h/(2*B)
assert curv>1
def fp(a):
    y=(a-ac)/s
    return -h*(6*z('1.63')-h*a)/(2*B)-a/2+g*(z('1.63')-g*a)/b-y*y/(2*s*(1-y))
lo,hi=z('1.49623'),z('1.49626')
assert fp(lo)>0 and fp(hi)<0 and 6*z('1.63')-h*lo<2*B.sqrt()
a=hull('1.49','1.50')
d=2-a
k=beta*d
l=z('1e-9')
tau=z('1e-5')
lam=z('2e-11')
mass=z('.07')
amin=z('.15')
# Dependency-safe lower from monotonicity in d.
assert 1-z('.51')/(1-beta*z('.51'))>amin
Qmin=l*(1-k)**2/d
r=lam/Qmin
assert r<z('.03')
angular=lam*(1-mass-(1-amin)/(1-r))/2
signal=mass**3*(z('1.63')+g*a-4*g)
row=(signal-tau)**2/(2*b)
net=tau**2/(8*b)-6*l*l.sqrt()*z(25).log()
mark=curv*min((lo-z('1.49'))**2,(z('1.50')-hi)**2)/2
target=z('4e-13')
assert signal>tau and net>0 and all(x>target for x in (angular,row,mark))
assert lam*(1-mass-(1-amin)/(1-z('.03')))/2>target
assert tau**2/(8*b)-6*z('1e-5')**(z('1.5'))*z(25).log()<0
assert angular<z('1e-12')  # The certified estimator itself excludes this strengthening.
print('E=1.63: uniform lower on angular test',angular.lower().str(14))
print('conditional field loss lower',row.lower().str(14))
print('complement of mark interval loss lower',mark.lower().str(14))
print('common-event decay exponent lower',net.lower().str(14))
print('all three losses exceed 4e-13; 1e-12 exceeds the angular estimator')
phi=hull('.29439','.29440')
gap=(1-B.sqrt()*phi)**2/phi
assert phi<1/B.sqrt() and gap>z('.008') and gap<z('.01')
print('ground upper-edge gap',gap.str(8))

# Smallest positive-distance row on the 0.0001 grid, evaluated at the exact decimal.
def slope_at(e,a):
    y=(a-ac)/s
    return -h*(6*e-h*a)/(2*B)-a/2+g*(e-g*a)/b-y*y/(2*s*(1-y))
e=z('1.558')
brlo,brhi=z('1.4375530'),z('1.4375532')
assert slope_at(e,brlo)>0 and slope_at(e,brhi)<0 and 6*e-h*brlo<2*B.sqrt()
a=hull('1.437548','1.437559')
d=2-a
ell=z('1e-22')
tau=z('2e-15')
lam=z('4e-28')
amin=z('.00015')
m0=z('.00007')
assert 1-z('.562452')/(1-beta*z('.562452'))>amin
r=lam/(ell*(1-beta*d)**2/d)
ang=lam*(1-m0-(1-amin)/(1-r))/2
mu=m0**3*(e-g*(4-a))
loss=(mu-tau)**2/(2*b)
assert mu>tau and ang>z('1e-32') and loss>z('1e-32')
assert tau**2/(8*b)>6*ell*ell.sqrt()*z(25).log()
assert curv*min((brlo-z('1.437548'))**2,(z('1.437559')-brhi)**2)/2>z('1e-32')
assert ang<z('2e-32')
print('E=1.558: rigorous strict decrement >1e-32; this angular estimator is below 2e-32.')

# Use the integrated log remainder, rather than its worst value, to localize the band.
a=hull('1.4959','1.4966')
e=z('1.63')
ell=z('.000004')
tau=z('.00029')
lam=z('.000002')
m0=z('.14')
minQ=z('.70')
alpha=z('.17')
d=2-a
assert (1-beta*d)**2/d>minQ
assert 1-z('.5041')/(1-beta*z('.5041'))>alpha
fraction=2/(3*arb.pi())*ell**(z('1.5'))
net=tau**2/(8*b)-6*z(25).log()*fraction
r=lam/(minQ*ell)
# rho(x)<=sqrt(2-x)/pi. Integrate (2-x)^(-3/2) off the band.
remainder=lam**2/(2*(1-r))*2/(arb.pi()*minQ**2*ell.sqrt())
ang=(lam*(alpha-m0)-remainder)/2
mu=m0**3*(e-g*(4-a))
tail=(mu-tau)**2/(2*b)
lo=z('1.49623'); hi=z('1.49626')
loc=curv*min((lo-z('1.4959'))**2,(z('1.4966')-hi)**2)/2
assert mu>tau and net>0 and min(ang.lower(),tail.lower(),loc.lower())>z('2e-8')
assert ang<z('3e-8')
print('At 1.63 sharper angular, scalar, outer-mark and net floors:',
      *(x.lower().str(12) for x in (ang,tail,loc,net)))
