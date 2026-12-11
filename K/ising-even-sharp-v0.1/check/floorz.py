"""Rational enclosure of the sharp limiting obstruction (standard library)."""
from fractions import Fraction as F
if not __debug__:raise SystemExit("enable assertions")
def bound(y):
 assert 0<y<=F(1,3)
 N=50
 g=sum(y**n/((2*n+3)*(2*n+4)) for n in range(N))+1/(2*(1+y))
 dg=sum(n*y**(n-1)/((2*n+3)*(2*n+4)) for n in range(1,N))-1/(2*(1+y)**2)
 err=y**N/(1-y)
 derr=N*y**(N-1)/(1-y)+y**N/(1-y)**2
 f=(1+y*y)*g;d=2*y*g+(1+y*y)*dg
 return f,f+(1+y*y)*err,d,d+2*y*err+(1+y*y)*derr
l,h=F(1,4),F(1,3)
for _ in range(53):
 y=(l+h)/2
 _,_,d,u=bound(y)
 if d>0:h=y
 elif u<0:l=y
 else:break
a,b,d,u=bound(l)
assert u<0<bound(h)[2]
lo=1/(1+2*b); hi=1/(1+2*(a+d*(h-l)))
print('y',float(l),float(h),'c',float(lo),float(hi))
assert F('0.4887593469')<lo<hi<F('0.4887593470')
q=F('0.534368'); c=F('0.4887593469')
p=10**1024; w=F(1,10**1536)
assert w*w*p**3==1
assert 2*(c+2*(1-c-w)+p*w/2)<4
assert p*(p-2)*w/4>10**510
assert F(11,4)**800*3<10**355
assert F(11,4)**1013*3<10**450 and 45*(1-q)>16*(1+q*q)
y=q*q
g=bound(y)[1]
gain=y*y/(1+y*y)*((1-c-w)/(2*c)-g)
# Four Gaussian tails at eight standard deviations; log(1-b) >= -2b
loss=8*F(3,8)**32
print('finite witness gain >',float(gain),'loss <',float(loss),'net >',float(gain-loss))
assert gain-loss>F('0.000000000005')
assert hi<F('.488759346943') and lo>F('.488759346942')
print('PASS: explicit finite three-order witness')
