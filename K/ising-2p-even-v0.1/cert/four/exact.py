"""Formal expansion in Q[t,m,x,q]/q^5. No floating-point coefficients."""
from fractions import Fraction as Q
class Poly:
 def __init__(self,d):
  self.d={u:v for u,v in d.items() if v}
 def __add__(a,b):
  d=a.d.copy()
  for i,v in lift(b).d.items():d[i]=d.get(i,0)+v
  return Poly(d)
 __radd__=__add__
 def __neg__(a):return a*(-1)
 def __sub__(a,b):return a+(-b)
 def __rsub__(a,b):return b+(-a)
 def __mul__(a,b):
  d={}
  for (i,j,k,l),v in a.d.items():
   for (I,J,K,L),w in lift(b).d.items():
    if l+L>4:continue
    u=(i+I,j+J,k+K,l+L)
    d[u]=d.get(u,0)+v*w
  return Poly(d)
 __rmul__=__mul__
 def __pow__(a,n):
  b=lift(1)
  for _ in range(n):b=b*a
  return b
 def __truediv__(a,n):return a*Q(1,n)
 def coef(a,n):return Poly({(i,j,k,0):v for (i,j,k,l),v in a.d.items() if l==n})
def lift(a):return a if isinstance(a,Poly) else Poly({(0,0,0,0):Q(a)})
t,m,x,q=[Poly({tuple(int(i==k) for i in range(4)):Q(1)}) for k in range(4)]
R=x*x;u=t+m;r=m*u;v=1-r;z=R*r;H=x-R*m
corr=q*R+(1-R)*q**3;d=q*H-q*q*x/2;y=t+d
# Phi(y)/Phi(t), phi(y)/Phi(t)
he=[1,t,t*t-1,t**3-3*t,t**4-6*t*t+3]
from math import factorial
F=1+m*sum((-1)**i*he[i]*d**(i+1)/factorial(i+1) for i in range(4))
f=m*sum((-1)**i*he[i]*d**i/factorial(i) for i in range(5))
M=corr+y*y*corr**2/2+(y*y-1)**2*corr**3/6+(y**3-3*y)**2*corr**4/24
My=y*corr**2+2*y*(y*y-1)*corr**3/3+(y**3-3*y)*(3*y*y-3)*corr**4/12
Z=F*F+f*f*M-1
assert not Z.coef(0).d
logp=sum((-1)**(i+1)*Z**i/i for i in range(1,5))
b=(F*f+f*f*(My/2-y*M))*sum((-Z)**i for i in range(5))
B=(1+q)*(logp-2*b*d-(b-m)**2-corr*b*b)
C=(1-q*q)*(b.coef(1)*q+b.coef(3)*q**3)
G=B-q*q/2-q**4/12+(1-R)*C*C+(1-R)*q*q*(q*(u+2*R*m)+4*C)**2/4+(q*(1+z)+2*x*C)**2*(1-q*q)/2
assert not G.coef(0).d and not G.coef(2).d
k=m*(u*u-v);l=m*(3*u+m-u**3-4*m*u*u-m*m*u)
A=v*(-Q(7,12)+2*z-Q(3,2)*z**2-2*x**3*k/3)+R**2*(v*l-3*k*k)/12
A+=R**3*(k*k/2+v*(-r*l/2+k*k/6+x*k*l/3))
A+=R**4*(v*(l*l/24+l*r*r/4+r**4/4)-r*r*k*k/4)
b20=k*H*H/2+R*(r*r-m*(m*v-u*r))*H+R*R*(t*m*m-t*t*m*r+2*m**3*r)/2
A+=r*(-x*v+R*r*x-b20+v*x/2)**2
A+=v*(1-R)*((u+2*R*m-4*r*x)**2/4)
assert not (G.coef(4)*v-A).d
print('PASS: formal coefficients 0, 2 and 4')
