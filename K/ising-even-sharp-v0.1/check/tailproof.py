"""Analytic tail at a = min g, including its tangency. See sharp.pdf, Sections 7 and 8."""
from backend import iv,IV
from fractions import Fraction as F
from floorz import hi,lo,l,h
if not __debug__:raise SystemExit('enable assertions')
t=IV(6.5); m=iv.phi(t)/iv.Phi(t);r=m*(t+m)
assert m.hi<3e-10 and r.hi<2e-9 and (2*iv.phi(t)/t).hi<1e-10
assert (iv.phi(t)/(2*iv.Phi(t)-1)).hi<3e-10
assert ((1+2*r)/(2*iv.sqrt(iv.const('.488759346942')))).hi<.716
assert (iv.log(2*iv.Phi(t))-r/2-IV(.716).sqr()).lo>.18
q=F(1,8);Q=F(63,64);M=F('3e-10');C=M/2;Z=F('1.000000002')
a=F('.524');assert F('.522')<(1/hi-1)/2<(1/lo-1)/2<a
E=F('1e-10')/q**4+4*C**2/q**4+(Z**2-1)/(2*q*q)+2*Z*C/q**3+2*C**2/q**4+C**2/((1-Q**2)*q**4)
assert 132*Q<130
eps=(Z-1)+130*(M+C/q)
E+=a*(2*eps+eps**2)
L=F('.525');H=F('.545')
dist=min(l-L*L,H*H-h)
assert dist>0 and dist**2/16>E and (1-F('.999')**2)/4>E
print('outer tail',float(E),'gap',float(dist**2/16-E))
assert F(256,10**7)*F(4,3)+(a-F(32,65))*F('1.001')**2+a*F('.00001')<F(1,12)
# Central q strip, z>=.999. Set v=xt, y_-=t-Kx.
X=F('.57'); J=F('.999')
assert X*X>F(49,151)
assert (1+L)*(L/(1+L**2)+4*F('.522')*L**3/(1+L**4))*J>F('1.05')
assert (1+H)*(H*Z/(1+H**2)+4*a*H**3*(Z+2*X*M)/(1+H**4))<F('1.14')
assert X*F('1.14')<F('.65') and F('1.14')/F('6.5')<F('.18')
assert (1-H)*F('5.85')**2/(1+F('5.85')**2)>F('.441')
assert F('1.01')*(H**2/(1+H**2)+2*a*H**4/(1+H**4))<F('.32')
assert F('1.01')*4*a*H**4/(1+H**4)<F('.18')
assert ((1+m/t)/iv.Phi(t)).hi<1.000001 and (1/iv.Phi(t)).hi<1.000001
assert (1/(2*iv.Phi(iv.const('5.85'))-1)).hi<1.001
assert (iv.phi(iv.const('5.85'))*iv.const('1.001')).hi<2.0e-8
assert (8*iv.const('1.001')**2*t*iv.phi(t)*iv.exp(iv.const('1.3')*t)).hi<.001
b=F('2e-8')
assert 1+1/(1-H**2)+2*X**2+16*a*X**2*H**2<8
gap=(J-4*X*b/L)**2/(1+H**4)-4*X**2*(b/L)**2/(1-H**2)-H**2*(Z+4*X*M+6*X*b/L)**2
assert L**4*gap>F('.045')
assert (2-F('.488759346942'))/F('.488759346942')<F('3.11')
# Monotone endpoint lower bounds and positive exponential Taylor polynomial.
def exp14(x):return sum(x**j/__import__('math').factorial(j) for j in range(15))
worst=100
for i in range(999,3000):
 v=F(i,1000) if i>999 else F('.998')
 w=F(i+1,1000);x=w/F('6.5')
 cost=F('2.01')+F('.32')*w*w+F('.18')*w
 save=F('.045')*(1-F('3.11')*x*x)**2/x**2/(F('1.00001')-J/w)
 loss=F('.441')*exp14(F('1.05')*v-(F('.18')*w)**2/2)
 worst=min(worst,loss+save-cost)
assert worst>F('.1')
assert F('.441')*exp14(F('1.05')*3-F('.22'))>F('2.01')+F('.32')*9+F('.18')*3
print('central tail margin',float(worst),'PASS')
