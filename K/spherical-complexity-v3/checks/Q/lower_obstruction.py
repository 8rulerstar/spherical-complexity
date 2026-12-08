"""E=1.60 universal raw-pair obstruction; directed balls and the improvement witness."""
from flint import arb, ctx
ctx.prec=150
def z(s):return arb(str(s))
g=z('.35').sqrt();b=z('.3');s=z(9)/16;ac=2-s;beta=7/z(9)
E=z('1.60');h=4*g;BG=z('10.4');eps=z('4e-8')
def score(a):
    v=(a-ac)/s
    return -h*(6*E-h*a)/(2*BG)-a/2+g*(E-g*a)/b-v*v/(2*s*(1-v))
lo=z('1.473519');hi=z('1.473520')
assert score(lo)>0 and score(hi)<0 and 6*E-h*lo<2*BG.sqrt()
curv=z('.5')+g*g/b-h*h/(2*BG)
assert curv>1
t=(2*eps/curv).sqrt()
a=(lo-t).union(hi+t)
d=2-a;k=beta*d
alpha=1-d/(1-k)
qmin=(1-k)**2/d
assert alpha>z('.1074') and qmin>z('.65')
ell=z('9e-6');lam=z('.49')*ell
r=lam/(ell*z('.65'))
cor=lam/(1-r)/(arb.pi()*z('.65')**2*ell.sqrt())
m=z('.1074')-2*eps/lam-cor
q=z('.080');assert m>q
ang=-(ell*ell.sqrt())/(3*arb.pi())*(-(q/m)**2).log1p()
# For the symmetric mixed blocks, use the original whitened plane coordinates.
ct=(1-q*q).sqrt()
ymax=2*g*(2-a.lower())*q/(ct*(6*b).sqrt())
emax=(E-g*a.lower())/b.sqrt()
# Shared bin angles q/m are positive on the band, zero outside. Both plane-target
# magnitudes are <= ymax, and all transverse whitened gradient norms are bounded.
V=4*g*g*4/(6*b)
op=q**6+2*z(6).sqrt()*q**5+5*q**4+q**5
assert op<z('.001')
norm2=(q**6*emax+z(6).sqrt()*q**5*ymax)**2+(z(6).sqrt()*q**5*emax+5*q**4*ymax)**2+q**10*V
Rlo=E+g*a.lower()-4*g
lin=Rlo**2*q**6/b
net=lin-norm2/(1-op)-ang
assert net>z('2.95e-9')
# This same sufficient certificate cannot supply a 5e-9 margin.
assert net<z('5e-9')
print('mark interval',a.lower().str(16),a.upper().str(16),'band mass floor',m.str(17),'q',q.str(4))
print('linear gain floor',lin.str(14),'inverse remainder ceiling',(norm2/(1-op)).str(14),'angular ceiling',ang.str(14))
print('raw pair excess lower estimator',net.str(16),'2.95e-9 passes; strengthened 5e-9 fails at the same input')
