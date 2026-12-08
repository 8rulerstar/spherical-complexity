"""Quartic row cumulants and Uvarov update for an edge-contact Jacobi history."""
from pathlib import Path
import csv
import numpy as np
from scipy.special import ndtr
from scipy.optimize import brentq
from numpy.polynomial import polynomial as poly
from math import sqrt,exp,pi,comb

P=Path(__file__).absolute().parent
EC=.672132975911
def mills(x):return exp(-x*x/2)/(sqrt(2*pi)*ndtr(x))
def one(e):
    m=2*e
    z=brentq(lambda z:z+mills(z)-m,-3,3)
    return 1-mills(z)*(z+mills(z))
def row(m,v):
    d=2-m
    z=brentq(lambda z:(1-mills(z)*(z+mills(z)))/(z+mills(z))**2-v/m**2,-4,5)
    tau=m/(z+mills(z)); h=mills(z)
    raw=[1.,0.,v];third=tau**3*((z*z-1)*h+3*z*h*h+2*h**3)
    fourth=tau**4*(3-(z**3+3*z)*h-4*h*(z*z+2)*h+6*h*h*(1-z*h)-3*h**4)
    raw += [third,fourth]
    def add(x,y):return {ij:x.get(ij,0)+y.get(ij,0) for ij in x.keys()|y.keys()}
    def scale(t,x):return {k:t*v for k,v in x.items()}
    def mul(x,y):
        w={}
        for (i,j),a in x.items():
            for (k,l),b in y.items():w[i+k,j+l]=w.get((i+k,j+l),0)+a*b
        return w
    def E(x):return sum(a*raw[i]*raw[j] for (i,j),a in x.items())
    X=[{(1,0):1,(0,1):1},{(2,0):1,(0,2):1,(0,0):-2*v}]
    H=add(scale(d/v,X[0]),{(1,1):d*d/(v*v)})
    H2=mul(H,H)
    V=np.array([[E(mul(x,y)) for y in X] for x in X])
    k=np.array([E(mul(x,H))+.5*E(mul(x,H2)) for x in X])
    I4=.5*k@np.linalg.solve(V,k)-E(mul(H2,H))/6-(E(mul(H2,H2))-3*E(H2)**2)/24
    return 1/6+2*d-v+1.5*d*d-I4

def tail_cost(m,s,L):
    # Coefficient of the pair Gaussian cost change for j >= 1.
    # Orthogonal polynomial recurrence at the upper edge, using orthonormal values
    # phi_j and products P_j P_{j+1}/H_j.
    d=2-m;v=d*(1+s);r=[0.]+[s/(1+(j-1)*s) for j in range(1,L+2)]
    A=[m]+[r[j+1]-r[j] for j in range(1,L)]+[-r[L]]
    B=[v]+[1-r[j+1]**2 for j in range(1,L)]+[1.]
    phi=[1.]
    for j in range(L+1):
        phi.append(((2-A[j])*phi[j]-(sqrt(B[j-1])*phi[j-1] if j else 0))/sqrt(B[j]))
    K=np.cumsum(np.square(phi));T=[sqrt(b)*phi[i]*phi[i+1] for i,b in enumerate(B)]
    # series evaluated in long double to absorb cancellations for larger depths
    K=np.array(K,dtype=np.longdouble);T=np.array(T,dtype=np.longdouble)
    ans=np.longdouble(0)
    for j in range(1,L+1):
        aj=np.array([A[j]]+[T[j]*(-K[j])**(i-1)-T[j-1]*(-K[j-1])**(i-1) for i in range(1,5)])
        logb=np.array([0.]+[(-1)**(i+1)*(K[j+1]**i+K[j-1]**i-2*K[j]**i)/i for i in range(1,5)])
        eb=np.zeros(5,dtype=np.longdouble);eb[0]=1.
        for k in range(1,5):eb[k]=sum(i*logb[i]*eb[k-i] for i in range(1,k+1))/k
        ans+=np.dot(aj,aj[::-1])/2+B[j]*eb[4]-logb[4]
    return float(ans)
if __name__=='__main__':
    rows=[]
    for e in [EC,.6722,.673,.674,.68,.69,.70,.72]:
        m=2*e;v=one(e);s=v/(2-m)-1
        for L in [1,2,4,8,16,32,64,128,256,512]:
            row4=row(m,v);cost=tail_cost(m,s,L)
            rows.append((e,s,L,row4,cost,row4-cost))
    with (P/'quartic.csv').open('w') as fp:
        w=csv.writer(fp);w.writerow(['e','s','L','row_q4','extra_history_q4','pair_excess_q4']);w.writerows(rows)
    for line in rows:
        if line[2] in (1,16,128,512):print(*line)
