"""Outward-rounded constants of the local physical action and hard cubic."""
from flint import arb as A, ctx
from pathlib import Path
ctx.prec = 256
phi0=(2*A.pi()).rsqrt()
def ds(t):
    k=2*phi0*(-t*t/2).exp()/(-t/ A(2).sqrt()).erfc()
    m=t+k
    b=1+t*m
    c=2*m+t*b
    h=3*b+t*c
    v=b-m*m
    h3=c-3*m*b+2*m**3
    h4=h-4*m*c+6*m*m*b-3*m**4
    D=m+v-2
    kap=h4+4*h3-3*v*v-2
    return D,m,v,h3,kap
lo,hi=A('1.08'),A('1.10')
assert ds(lo)[0]<0<ds(hi)[0]
_,_,v,s,_=ds(lo.union(hi))
assert v+s>0
for _ in range(190):
    mid=(lo+hi)/2
    d=ds(mid)[0]
    if d<0:
        lo=mid
    elif d>0:
        hi=mid
    else:
        break
_,m,v,s,k=ds(lo.union(hi))
dp=2+2*s/v
qscale=dp/v**2
theta=k**2/(4*v**3)
c3=dp**3/(6*v**3)
c5=c3*(theta*qscale)**2/4
vals={'critical energy':m/2,'critical variance':v,'D slope':dp,'soft fourth cumulant':k,
      'cubic':c3,'breakpoint over overlap':theta,'RS minus 1RSB (fifth power)':c5}
for name,value in vals.items():
    print(name,value.str(49))
def inside(x,a,b):
    return bool(x>A(a) and x<A(b))
assert inside(c3,'14.406097032874389756018635','14.406097032874389756018636')
assert inside(c5,'64.38691140045','64.38691140046')
# Same test, displace the target below the actual value.
assert not inside(c3,'14.406097032874389756018630','14.406097032874389756018631')
assert not inside(c5,'64.38691140040','64.38691140041')
