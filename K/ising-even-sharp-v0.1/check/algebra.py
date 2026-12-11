"""Symbolic checks of the high-order correction and cancellation; no quadrature."""
import sympy as s
from backend import iv, IV
if not __debug__:raise SystemExit('enable assertions')
q,x,z,m,C,a,k,Q=s.symbols('q x z m C a k Q',positive=True)
D=x*q*z/(1+q**2)+4*a*x*q**3*(z+2*x*m)/(1+q**4)
W4=(z+2*x*m+4*x*C/q)**2/(4*(1+q**4))-x*x*(C/q)**2/(1-q**2)
f=(q*z+2*x*C)**2/(2*(1+q**2))+4*a*q**4*W4-2*C*D
assert s.cancel(f.diff(C).subs(C,0))==0
ref=q*q*z*z/(2*(1+q*q))+a*q**4*(z+2*x*m)**2/(1+q**4)
coef=2*x*x/(1+q*q)+16*a*q*q*x*x/(1+q**4)-4*a*q*q*x*x/(1-q*q)
assert s.cancel(f-ref-coef*C*C)==0
# Q represents q^k. Both sides are contributions per unit omega_k.
S=z/x+(k-2)*m
pre=(1-Q/q**2)*C**2/(1-q*q)+Q/q**2*(q*S+k*C)**2/(k*(1+Q))
wk=Q/q**4*((z-2*x*m+k*x*(m+C/q))**2/(k*(1+Q))-x*x*(C/q)**2/(1-q*q))
assert s.cancel(pre-C*C/(1-q*q)-q**4*wk/x**2)==0
t=IV(15/32);mm=iv.phi(t)/iv.Phi(t)
assert (mm*(t+mm)).hi<.55
assert (t+mm).lo>.98 and (iv.phi(IV(1))/iv.Phi(IV(1))).lo>.28
print('PASS: cancellation, restored order kernel, small-overlap slope constant')

# Appendix B and C, P = q**(k-2). Remove the energy window multipliers.
P,S,Z=s.symbols('P S Z')
H=1-q*q
mgf=(1+P*q*q)*(S+Z)**2+2*k*q*P*(S+Z)*C+k*C*C/H*(1+P*((k-1)*H-q*q))
raw=mgf-2*S*(S+Z)+S**2
target=Z**2+P*(q*(S+Z)+k*C)**2+k*(1-P)*C**2/H
assert s.cancel(raw-target)==0
arg=-q*P*(q*S+k*C)/(1+q*q*P)
assert s.cancel(target.subs(Z,arg)-P*(q*S+k*C)**2/(1+q*q*P)-k*(1-P)*C**2/H)==0
print("PASS: pair moment, square completion, optimizer")
