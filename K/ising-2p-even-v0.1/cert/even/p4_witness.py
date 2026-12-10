"""Certified strict violation of the unrestricted pair condition, not of typical equality."""
import iv
from iv import IV, const, sqrt, log, phi, Phi, Phi2
c=q=IV(.5); e=const('0.77')
A=IV(1.5); B=IV(3.5); S=sqrt(A); L=IV(1)/3
def data(t):
    m=phi(t)/Phi(t); u=t+m
    return u-2*S*e-L*m,u,m
lo=1.; hi=2.5
for i in range(42):
    a=(lo+hi)*.5
    h=data(IV(a))[0]
    if h.hi<0:lo=a
    elif h.lo>0:hi=a
    else:break
assert data(IV(lo))[0].hi<0<data(IV(hi))[0].lo
t=IV(lo,hi)
_,u,m=data(t)
sig=log(IV(2))-e.sqr()+log(Phi(t))+(1-L)*m.sqr()/2
D=2*sqrt(c)*e-sqrt(c)*m/S-1-c*m*u/A
f=(q.sqr()+q**4)/4
a=q/2+q**3
b=IV(.5)+3*q.sqr()
w=[(1+q)/2,(1-q)/2]
j=IV(0); T=[]
for i,(s,y) in enumerate([(1,const('1.951')),(-1,const('1.2724'))]):
    r=s*a/A
    prob=Phi2(y,y,r)
    z=phi(y)*Phi(y*sqrt((1-r)/(1+r)))/prob
    T.append(S*w[i]*(y+(1+r)*z))
    j=j+w[i]*(log(prob)+(1+r)*z.sqr())
T0=T[0]+T[1]; X=(T[0]-T[1]-q*T0)/sqrt(1-q.sqr())
G=[[A+B+q*a+q.sqr()*b,A+q*a,sqrt(1-q.sqr())*(a+q*b)],
   [A+q*a,.5+f,sqrt(1-q.sqr())*a],
   [sqrt(1-q.sqr())*(a+q*b),sqrt(1-q.sqr())*a,A+b*(1-q.sqr())-q*a]]
v=[T0,e,X]; cost=IV(0)
for i in range(3):
    assert G[i][i].lo>0
    cost=cost+v[i].sqr()/G[i][i]
    for k in range(i+1,3):
        ratio=G[k][i]/G[i][i]
        v[k]=v[k]-ratio*v[i]
        for l in range(i+1,3): G[k][l]=G[k][l]-ratio*G[i][l]
psi=log(IV(2))-sum(x*log(x) for x in w)-cost+j
gap=psi-2*sig
for n,x in [('t',t),('Sigma',sig),('D',D),('pair trial',psi),('gap',gap)]:print(n,x)
if not (sig.lo>0 and D.hi<-.004 and gap.lo>.00119):raise ArithmeticError
print('P4 PAIR VIOLATION CERTIFIED')
