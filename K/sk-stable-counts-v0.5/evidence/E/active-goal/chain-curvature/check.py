"""Exact moments and susceptibility for finite Jacobi trials, with a separate contour integral."""
from fractions import Fraction as F
from pathlib import Path
import math,csv,sys
import numpy as np
from scipy.integrate import quad
from flint import fmpq, fmpq_poly as Poly,fmpq_mat
P=Path(__file__).resolve().parent
D=F(13,20)
def Q(x):return fmpq(x.numerator,x.denominator)
def profile(s,L,de=F(0)):
    m,v=2-D,D*(1+s)
    r=[None]+[s/(1+(j-1)*s) for j in range(1,L+2)]
    a=[m]+[r[j+1]-r[j] for j in range(1,L)]+[-r[L]-de]
    b=[v]+[1-r[j+1]**2 for j in range(1,L)]+[F(1)]
    threshold=1-s-v/(2+m)
    for j in range(2,L+1):
        threshold=(1-r[j])*threshold/(1+r[j]+threshold)
    return a,b,threshold
def rational_transfer(a,b):
    z=Poly([0,1]);num=den=Poly([1])
    for k in reversed(range(len(a))):
        num,den=den,(1-Q(a[k])*z+z*z)*den-Q(b[k])*z*z*num
    return num,den
def impulse(p,q,n):
    out=[]
    for k in range(n+1):
        out.append(p[k]-sum(q[j]*out[k-j] for j in range(1,min(k,q.degree())+1)))
    return out
def norm2(p,q):
    d=q.degree();g=impulse(p,q,max(d,p.degree()))
    A=[[fmpq(0) for j in range(d+1)] for i in range(d+1)]
    b=[]
    for i in range(d+1):
        for j in range(d+1):A[i][abs(i-j)]+=q[j]
        b.append([sum(g[k]*p[k+i] for k in range(max(0,p.degree()+1-i)))])
    return fmpq_mat(A).solve(fmpq_mat(b))[0,0]
def f(x):return float(int(x.numerator)/int(x.denominator))
def independent(a,b,L):
    a,b=tuple(map(float,a)),tuple(map(float,b))
    def integrand(th):
        z=2*math.cos(th); y=complex(math.cos(th),-math.sin(th));G=y
        for ak,bk in reversed(list(zip(a,b))):G=1/(z-ak-bk*G)
        return 2/math.pi*G.imag**2
    knots=[0,*[2.**(-j) for j in range(36,0,-1)],*[math.pi*i/(4*L) for i in range(1,4*L)],math.pi]
    pts=sorted(set(knots))
    return sum(quad(integrand,a,b,epsabs=1e-11*(b-a),epsrel=5e-9,limit=100)[0] for a,b in zip(pts,pts[1:]))
def do(s,L):
    a,b,threshold=profile(s,L)
    p,q=rational_transfer(a,b)
    assert q(1)==0 and q(-1)!=0
    assert p(1)!=0 and q.derivative()(1)!=0
    r_free=2-D-1-s
    g=impulse(p,q,2*L)
    expected=[Q(sum(r_free**j*(1+s*(k-j)) for j in range(k+1))) for k in range(2*L+1)]
    assert g==expected
    de=threshold/4
    a,b,_=profile(s,L,de);p,q=rational_transfer(a,b)
    assert q(1)>0 and q(-1)>0
    assert impulse(p,q,2*L)==expected
    m2=norm2(p,q);partial=sum(i*i for i in expected)
    assert m2>partial
    independent_m2=independent(a,b,L)
    assert abs(independent_m2/f(m2)-1)<3e-7
    curv=-fmpq(1,2)/m2
    threshold_bound=-fmpq(1,2)/sum(Q(1+s*k)**2 for k in range(2*L+1))
    assert threshold_bound<curv<0
    rejected=rational_transfer(*profile(s,L,2*threshold)[:2])[1](-1)
    assert rejected<0
    print('s,L',s,L,'de',float(de),'curvature',f(curv),'H2',f(m2),'direct',independent_m2,'bad lower edge determinant',f(rejected),flush=True)
    return [s,L,float(de),f(curv),f(threshold_bound),f(m2),independent_m2,f(rejected)]
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    for m,v,a in ((F(5,4),F(3,5),F(-1,10)),(F(5,4),F(3,5),F(1,10)),(F(6,5),F(3,5),F(-2,10))):
        k=2-v-2*a*m+2*a*a
        b=1-a*a
        quadratic=-v+((m-2*a)**2*v*b+4*a*(m-2*a)*v*v+k*v*v)/(2*(k*b-4*a*a*v))
        p,q=rational_transfer([m,a],[v,F(1)])
        assert -fmpq(1,2)/norm2(p,q)==Q(quadratic)
        print('one-cell direct Gaussian vs susceptibility',m,v,a,quadratic)
    results=[do(s,L) for s,L in [(F(1,8),1),(F(1,8),4),(F(1,8),8),(F(1,8),16),(F(1,8),24),(F(1,16),4),(F(1,16),16),(F(1,16),32)]]
    with (P/'susceptibility.csv').open('w') as fp:
        w=csv.writer(fp);w.writerow(['s','L','terminal_detuning','pinned_q2','negative_bound_from_truncated_moments','exact_H2_display','quadrature_H2','bad_lower_edge_det']);w.writerows(results)
    assert results[3][3]>-.001
    print('claimed curvature <= -.001 for s=1/8,L=16 fails on exact computation')
