"""Independent finite-replica graph enumeration for the breakpoint and RS/1RSB splitting."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import csv
import sympy as s
import mpmath as m

x,M=s.symbols("x M")
# Contributions per replica from one edge four times, two adjacent double edges,
# and a cycle of length four.
E=(x-1)*(M*M-3)/48
W=(x-1)*(x-2)*(M-1)/8
L=(x-1)*(x-2)*(x-3)/8
Q=E+W+L
assert s.factor(s.diff(Q/(2-x)**4,x).subs(x,0)+(M-3)**2/768)==0
assert s.factor(s.diff((x-1)**2/(2-x)**4,x).subs(x,0))==0
D3=-(1-x)/(12*(2-x)**2)
assert s.diff(D3,x,2).subs(x,0)==s.Rational(1,96)
for n in range(2,8):
    values=(-2,-1,1,2)
    # Y=Z/sqrt(5/2), so sum_{a<b}Y_aY_b = ((sum Z)^2−sum Z²)/5.
    e2=e4=0
    for z in product(values, repeat=n):
        T=sum(z)**2-sum(v*v for v in z)
        e2+=T*T;e4+=T**4
    m2=F(e2,25*4**n); m4=F(e4,625*4**n)
    coefficient=(m4-3*m2*m2)/(24*n)
    args={x:n,M:s.Rational(34,25)}
    assert coefficient==Q.subs(args),(n,coefficient,Q.subs(args))
    if n>=4: assert coefficient!=(E+W+L/2).subs(args)
print("Exact finite traces for n=2..7, non-Rademacher single site; halved four-cycle rejected.")
m.mp.dps=65
phi=lambda x:m.exp(-x*x/2)/m.sqrt(2*m.pi)
Phi=lambda x:m.erfc(-x/m.sqrt(2))/2
def moments(t):
    r=phi(t)/Phi(t); a=t+r
    moments=[m.mpf(1),a]
    for j in range(2,5):moments.append(t*moments[-1]+(j-1)*moments[-2])
    v=moments[2]-a*a
    k=sum(m.binomial(4,j)*(1-a)**(4-j)*moments[j] for j in range(5))-3*(1+v)**2
    third=moments[3]-3*a*moments[2]+2*a**3
    return a,v,k,third
t=m.findroot(lambda t:sum(moments(t)[:2])-2,1)
a,v,k,third=moments(t)
lambdaslope=(2+2*third/v)/v
Aslope=2*lambdaslope
U=k/v**2
xq=U**2*v/4
xdelta=U**2*Aslope/8
split=U**4*Aslope**5/12288
print("m1/q",m.nstr(xq,50),"m1/delta",m.nstr(xdelta,50))
print("RS−1RSB normalized by delta^5",m.nstr(split,50))
root=Path(__file__).resolve().parents[1]
data=list(csv.DictReader((root/"replica-action"/"direct-12.csv").open()))
for row in data:
    delta=m.mpf(row["delta"])
    xr=m.mpf(row["x_over_q"]); s5=m.mpf(row["canonical_RS_1RSB_split_over_delta5"])
    assert abs(xr-xq)<6*delta and abs(s5-split)<2400*delta
    print("delta",m.nstr(delta,9),"observed",m.nstr(s5,22),"breakpoint over q",m.nstr(xr,15))
