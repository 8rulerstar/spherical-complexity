"""Formal q^4 coefficient via Mehler's identity, no interval primitives."""
from sympy import QQ,ring
from math import factorial
if not __debug__:raise SystemExit('Enable assertions')
P,t,m,x=ring("t,m,x", QQ)
one=P.one
def poly(a):return [one*a]+[P.zero]*4
def add(*args):return [sum(v,P.zero) for v in zip(*args)]
def scale(a,c):return [v*c for v in a]
def prod(*args):
 a=poly(1)
 for b in args:a=[sum((a[i]*b[k-i] for i in range(k+1)),P.zero) for k in range(5)]
 return a
def series(a,coeff):
 assert not a[0]
 return add(*(scale(prod(*([a]*i)),c) for i,c in enumerate(coeff)))
def inv(a):return series(add(a,poly(-1)),[1,-1,1,-1,1])
def log(a):return series(add(a,poly(-1)),[0,1,QQ(-1,2),QQ(1,3),QQ(-1,4)])
q=[P.zero,one,P.zero,P.zero,P.zero];R=x*x;d=1-R;u=t+m;r=m*u;v=1-r;z=1+R*r
corr=add(scale(q,R),scale(prod(q,q,q),d))
dy=add(scale(q,x-R*m),scale(prod(q,q),-x/2))
der=[one,m]
for i in range(1,9):der.append(-t*der[i]-(i-1)*der[i-1])
f=[series(dy,[der[n+i]/factorial(i) for i in range(5)]) for n in range(6)]
def kernel(j):
 return add(*(scale(prod(f[i],f[i+j],*([corr]*i)),QQ(1,factorial(i))) for i in range(5)))
p=kernel(0);b=prod(kernel(1),inv(p));w=add(poly(1),q);bm=add(b,poly(-m))
block=prod(w,add(log(p),scale(log(w),-1),scale(prod(b,dy),-2),scale(prod(bm,bm),-1),scale(prod(corr,b,b),-1)))
C=prod(add(poly(1),scale(prod(q,q),-1)),[a if i%2 else P.zero for i,a in enumerate(b)])
h=add(scale(q,z),scale(C,2*x))
F=add(block,scale(prod(C,C,inv(add(poly(1),scale(prod(q,q),-1)))),d),scale(prod(h,h,inv(add(poly(1),prod(q,q)))),QQ(1,2)))
k=m*(u*u-v);l=m*(3*u+m-u**3-4*m*u**2-m**2*u);Z=R*r
A=-one*7/12+2*Z-3*Z**2/2-2*x**3*k/3+R**2*l/12
A+=R**3*(-r*l/2+k**2/6+x*k*l/3)
A+=R**4*(l**2/24+l*r**2/4+r**4/4)
H=x-R*m
b20=k*H**2/2+R*(r*r-m*(m*v-u*r))*H+R**2*(t*m*m-t*t*m*r+2*m**3*r)/2
Av=A*v-R**2*k**2/4+R**3*k**2/2-R**4*r**2*k**2/4+r*(-x*v/2+R*r*x-b20)**2+d*R*r*r*v
assert F[0]==F[2]==P.zero
assert F[4]*v==Av
print('PASS: formal coefficients at orders 0, 2, 4')
