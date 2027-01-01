"""보조정리 R (i) 용 공통 함수 (AR.md 2절).
Kred: 축소 가우스 모형 (f_a 는 어디서나, g 는 단위 구의 점들에서만. 단위 구 밖의 점 z 에서는 값과 접선 미분만 쓰고 지름 미분은 오일러 관계로 없앤다) 의 지수.
정확한 지수는 32-energy-exponent/check/identities.py 의 K."""
import sys
import os as _os;_ROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))+'/'
sys.path.insert(0,_ROOT+'e1check')
from common import *
from identities import cov,dot,pair,theta as Th
from mpmath import inverse,matrix,lu_solve,det,nstr,eigsy,fabs,mpf,sqrt,log
def mono(coef,deg):
    def f(j,q):
        w=coef
        for i in range(j):w=w*(deg-i)
        return w*q**(deg-j)
    return f
def tbasis(x):
    """x 에 수직인 정규직교 기저 (2, 3차원)."""
    d=len(x);n2=dot(x,x)
    if d==2:
        s=sqrt(n2);return [[-x[1]/s,x[0]/s]]
    out=[]
    cand=[[mpf(int(i==j)) for j in range(d)] for i in range(d)];cand.sort(key=lambda e:abs(dot(e,x)))
    for e in cand[:d-1]:
        v=[ei-dot(e,x)/n2*xi for ei,xi in zip(e,x)]
        for o in out:
            c=dot(v,o);v=[vi-c*oi for vi,oi in zip(v,o)]
        s=sqrt(dot(v,v));out.append([vi/s for vi in v])
    return out
def funcs(pts,unit):
    """(범함수 목록, 종류). 단위 점: 값 + 좌표 방향 미분 전부. 그 밖의 점: 값 + 접선 미분."""
    d=len(pts[0]);F=[];own=[]
    for i,x in enumerate(pts):
        F.append((x,mpf(1),[mpf(0)]*d));own.append(i)
        dirs=[[mpf(int(j==k)) for k in range(d)] for j in range(d)] if unit[i] else tbasis(x)
        for w in dirs:F.append((x,mpf(0),w));own.append(i)
    return F,own
def dvec(F,own,vals,grads):
    return matrix([c*vals[i]+dot(w,grads[i]) for (x,c,w),i in zip(F,own)])
def Pred(a,rho,b,pts,unit):
    rho=mpf(rho);xa=mono((1-rho)/a,a);xg=mono(rho/b,b);F,own=funcs(pts,unit);n=len(F);S=matrix(n)
    for i in range(n):
        for j in range(n):
            S[i,j]=cov(xa,F[i],F[j])+(cov(xg,F[i],F[j]) if unit[own[i]] and unit[own[j]] else 0)
    return S,F,own
def Pex(a,rho,b,pts,unit):
    """정확한 모형에서 (단위 구 밖의 점들의 g 값) = 0 을 조건으로 한 같은 범함수들의 공분산 (슈어 여행렬)."""
    rho=mpf(rho);X=mix(a,rho,b);xg=mono(rho/b,b);F,own=funcs(pts,unit);n=len(F);S=matrix(n)
    Z=[(x,mpf(1),[mpf(0)]*len(x)) for x,u in zip(pts,unit) if not u];m=len(Z)
    for i in range(n):
        for j in range(n):S[i,j]=cov(X,F[i],F[j])
    C=matrix(n,m);Sg=matrix(m)
    for i in range(n):
        for j in range(m):C[i,j]=cov(xg,F[i],Z[j])
    for i in range(m):
        for j in range(m):Sg[i,j]=cov(xg,Z[i],Z[j])
    return S-C*inverse(Sg)*C.T,F,own
def Kred(a,rho,b,pts,unit,vals,mus,grads=None,Pm=None):
    rho=mpf(rho);xa=mono((1-rho)/a,a);xg=mono(rho/b,b);n=len(pts)
    if grads is None:grads=[[mus[i]*c for c in x] for i,x in enumerate(pts)]
    S,F,own=Pred(a,rho,b,pts,unit) if Pm is None else Pm
    d=dvec(F,own,vals,grads);Q=(d.T*lu_solve(S,d))[0]
    G=matrix(n);A=matrix(n);th=mpf(0)
    for i in range(n):
        V=xa(2,dot(pts[i],pts[i]))+(xg(2,mpf(1)) if unit[i] else 0);th+=Th(V,mus[i])
        for j in range(n):
            G[i,j]=dot(pts[i],pts[j]);A[i,j]=xa(1,G[i,j])+(xg(1,G[i,j]) if unit[i] and unit[j] else 0)
    return mpf(n)/2+th+log(det(G))/2-log(det(A))/2-Q/2
def lmin(S):
    return min(eigsy(S,eigvals_only=True))
def opnorm(S):
    return max(abs(e) for e in eigsy(S,eigvals_only=True))
# 쌍 (tau, z)
def pairdata(p,k,hp,lp,rp):
    r=sqrt(p-k*k);zh=(k/sqrt(p),r/sqrt(p));xh=(r/sqrt(p),-k/sqrt(p))
    return [[mpf(1),mpf(0)],[k,r]],[lp*zh[0]+rp*xh[0],lp*zh[1]+rp*xh[1]],lp/sqrt(p)-k*rp/(sqrt(p)*r)
def Tex(X,p,E,yp,k,hp,lp,rp):
    pts,gz,mu=pairdata(p,k,hp,lp,rp)
    return K(X,pts,[E,hp],[yp,mu],grads=[[yp,mpf(0)],gz])
def Tred(a,rho,b,p,E,yp,k,hp,rp):
    lp=a*hp/sqrt(p);pts,gz,mu=pairdata(p,k,hp,lp,rp)
    return Kred(a,rho,b,pts,[True,False],[E,hp],[yp,mu],grads=[[yp,mpf(0)],gz])
