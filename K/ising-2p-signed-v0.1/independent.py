"""Stand-alone rational spot checks for Sections 2-4. No imports from the certificate."""
from fractions import Fraction as F
from math import comb
from itertools import product

# Compute raw signed energy/contrast covariances from the number of minus spins.
def covariance(k,s,q):
    h2=1-q*q
    u=s*q
    a=b=c=d=F(0)
    for i in range(k+1):
        mass=comb(k,i)*((1-u)/2)**i*((1+u)/2)**(k-i)
        contrast=k-2*i-k*u
        a+=mass*(-1)**i
        b+=mass*(-1)**i*contrast
        c+=mass*(-1)**i*contrast**2
        d+=mass*contrast**2
    assert d==k*h2
    assert (a,b,c)==(u**k,k*h2*u**(k-1),k*h2*u**(k-2)*((k-1)*h2-u*u))
    for S,C in [(F(3,4),F(-2,7)),(F(5,2),F(1,3)),(F(1),F(0))]:
        B=s*C/h2
        # Minimize the raw matrix quadratic directly by its Schur complement.
        raw=(a*S*S+2*b*S*B+(c+d)*B*B-(a*S+b*B)**2/(1+a))/k
        P=u**(k-2)
        last=P*(q*S+k*C)**2/(k*(1+P*q*q))
        assert raw==(1-P)*C*C/h2+last
        if s<0 and k%2: assert last<=0

# Ordinary power series, ascending coefficients, through degree four.
N=5
def co(x):return x if isinstance(x,L) else L([F(x)]+[F(0)]*4)
class L(list):
    def __add__(self,x):return L(a+b for a,b in zip(self,co(x)))
    __radd__=__add__
    __iadd__=__add__
    def __neg__(self):return L(-a for a in self)
    def __sub__(self,x):return self+-co(x)
    def __rsub__(self,x):return co(x)+-self
    def __mul__(self,x):
        y=co(x)
        return L(sum(self[j]*y[i-j] for j in range(i+1)) for i in range(N))
    __rmul__=__mul__
    def __truediv__(self,x):
        y=co(x);z=L()
        for i in range(N):z.append((self[i]-sum(y[j]*z[i-j] for j in range(1,i+1)))/y[0])
        return z
    def __rtruediv__(self,x):return co(x)/self
    def diff(self):return L([i*self[i] for i in range(1,N)]+[F(0)])
def channel(y,a,m):
    # ODE for log diagonal CDF, its half y-gradient and normalized density.
    b=co(m);g=co(m*m);ell=co(0)
    for i in range(4):
        dl=2*b*y.diff()+g*a.diff()
        db=g*((1-a)*y.diff()-y*a.diff()/(1+a))-b*(y*y.diff()+dl)
        dg=g*(a*a.diff()/(1-a*a)-2*y*y.diff()/(1+a)+y*y*a.diff()/((1+a)*(1+a))-dl)
        for out,val in [(b,db),(g,dg),(ell,dl)]:out[i+1]=val[i]/(i+1)
    return b,ell
def coefficient(t,m,x,z,lam,f2):
    q=L(map(F,[0,1,0,0,0]));R=x*x;r=m*(t+m);P=q*q*lam
    G=-q*q/2-q*q*q*q/12;C=co(0)
    for s in [-1,1]:
        a=s*q*(R+(1-R)*P);w=(1+s*q)/2
        y=t+s*q*(x*z/(1+R*r)-R*m)+q*q*f2
        b,ell=channel(y,a,m)
        G+=w*(ell+2*b*(t-y)-(b-m)*(b-m)-a*b*b)
        C+=w*(s-q)*b
    G+=(1-R)*(1-P)*C*C/(1-q*q)+(q*z+2*x*C)*(q*z+2*x*C)/(2*(1+q*q))
    assert C[1]==-r*x*z/(1+R*r)
    assert G[:4]==[0,0,(1-R*r)*(z*z-(1+R*r)**2)/(2*(1+R*r)),0]
    return G[4]
if not __debug__:raise SystemExit('enable assertions')
ks=[2,5,7,9,11,31,255,257,513]
for args in product(ks,[-1,1],[F(1,128),F(1,8),F(2,3),F(31,32)]):covariance(*args)
print('72 signed covariance cases, 216 square completions passed')
for t,m,x in product([F(1,2),F(5,4),F(5,2)],[F(1,5),F(1,3)],[F(1,4),F(2,3),F(1)]):
    r=m*(t+m)
    for z,f in [(0,0),(x*(t+m),0),(1+x*x*r,-x/2)]:
        vals=[coefficient(t,m,x,z,l,f) for l in map(F,[-1,F(-1,8),F(-1,512),0,F(1,512),F(1,8),1])]
        if f:assert len(set(vals))==1
print('378 exact derivative tests passed, including 18 critical fourth-order comparisons')
