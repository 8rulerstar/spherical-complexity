from backend import iv,IV
from fractions import Fraction as F
if not __debug__:raise SystemExit('enable assertions')
t=IV(5.5);m=iv.phi(t)/iv.Phi(t);r=(t+m)*m
assert m.hi<.00000012 and r.hi<.000001
assert (-iv.log(iv.Phi(t))).hi<.000000025
assert (iv.phi(t)/(2*iv.Phi(t)-1)).hi<.00000012
assert ((1+2*r)/(2*iv.sqrt(iv.const(".49")))).hi<.715
assert (iv.log(2*iv.Phi(t))-r/2-IV(.715).sqr()).lo>.18
M=F('.00000012');C=F('.00000006'); Z=F('1.000001');Q=F(63,64)
assert Q*132<130
worst=1
for i in range(128,1008):
 q=F(i,1024);b=F(i+1,1024)
 core=F('.000000025')/q**4+4*C**2/q**4+(Z**2-1)/(2*q*q)+2*Z*C/q**3+2*C**2/q**4+C**2/((1-Q**2)*q**4)
 h=max(b**(k-4)*(Z+k*(M+C/q))**2/(1+q**k) for k in range(4,130,2))
 h=max(h,b**126*(Z+130*(M+C/q))**2)
 base=F(1,12)+b*0+1/(2*(1+b*b))+q*q/30+q**4/56
 worst=min(worst,base-core-h*F(51,98))
print('middle tail margin',float(worst))
assert worst>0
assert F(256,10**7)*F(4,3)+(F(51,98)-F(32,65))*F('1.001')**2+F(51,98)*F('.00001')<F(1,12)
print('PASS')
