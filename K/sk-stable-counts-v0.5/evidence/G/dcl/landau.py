"""Canonical action of the full two-group saddle of DCL. Numerical constants."""
import mpmath as mp

mp.mp.dps = 70
phi = lambda x: mp.exp(-x*x/2)/mp.sqrt(2*mp.pi)
Phi = lambda x: mp.erfc(-x/mp.sqrt(2))/2
mills = lambda x: phi(x)/Phi(x)
depth = lambda a: (a+mills(a))/2
variance = lambda a: 1-mills(a)*(a+mills(a))
crit=mp.findroot(lambda a: variance(a)+2*depth(a)-2, 1)
ec=depth(crit)
ka=mills(crit)
y=crit-ka
v=variance(crit)
Dprime=2+mp.diff(variance,crit)/mp.diff(depth,crit)
cubic=Dprime**3/(6*v**3)
assert abs(cubic-mp.mpf('14.40609703287439')) < mp.mpf('1e-14')
print("critical energy",mp.nstr(ec,55))
print("canonical parameter",mp.nstr(y,55))
print("variance",mp.nstr(v,55))
print("cubic coefficient",mp.nstr(cubic,55))
# Canonical fourth-order contribution from the soft ray, hard saddle directions,
# and canonical-to-microcanonical transform.
r=1-ka
f4=r**4+4*r**3*ka-6*r**2*crit*ka+4*r*(crit**2-1)*ka+(3*crit-crit**3)*ka
Fk=-ka+(2*r-crit)*(v-1)
base4=-f4**2/48+v**2*f4/4-15*v**4/16
hard4=v**3/2-(v*Fk/2)**2/(2*(v-2))
ge= v/(2*(2-v))
def soft_only(e):
    a=mp.findroot(lambda t:depth(t)-e,crit)
    V=variance(a)
    d=2-2*e
    return (V**2-d**2)**3/(48*V**6)
soft4=mp.diff(soft_only,ec,4)/24
canon4=soft4-(base4+hard4)*(Dprime/v**2)**4
legendre4=Dprime**6*ge/(8*v**6)
quartic=canon4+legendre4
print("site fourth directional coefficient",mp.nstr(f4,50))
print("quartic canonical @ annealed conjugate",mp.nstr(canon4,50))
print("quartic conjugate shift",mp.nstr(legendre4,50))
print("quartic coefficient",mp.nstr(quartic,53))
assert abs(quartic-mp.mpf('25.34496282288392683')) < mp.mpf('1e-16')
