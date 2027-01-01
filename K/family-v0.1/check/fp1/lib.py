"""fp1 공통. 자료는 e1check/common.py 의 고친 판 (u 를 작업 정밀도까지 푼다) 을 그대로 쓴다."""
import sys
import os as _os;_ROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))+'/'
R_=_ROOT
sys.path.insert(0,R_+'e1check');sys.path.insert(0,R_+'E')
from common import mix,data
from identities import cov,K,pair
from mpmath import mp,mpf,log,sqrt,exp,expm1,matrix,lu_solve
def ua(a):
    a=mpf(a);lo,hi=mpf(10)**-12,1/(a-1);F=lambda u:-log(u)-(1-u)-(1-u)**2/(a*u)
    for _ in range(int(mp.prec)+40):
        c=(lo+hi)/2
        if F(c)<0:lo=c
        else:hi=c
    return lo
class Q:
    """한 점 (a, rho, b, eps) 의 모든 양. 기호는 P1.md 0절."""
    def __init__(s,a,rho,b,eps):
        rho=mpf(rho);eps=mpf(eps);b=int(b);s.a,s.rho,s.b,s.eps=a,rho,b,eps;p=1-eps;s.p=p
        X=mix(a,rho,b);s.X=X;D=data(X,p);s.D=D
        for k in D:setattr(s,k,D[k])
        s.R=b*eps;s.al=(1-rho)/a;s.va=(1-rho)*(a-1);s.B=X(2,mpf(1));s.v=X(2,p);s.ap=X(1,p);s.xi1=X(0,mpf(1));s.xip=X(0,p)
        s.n=s.m*sqrt(s.B);s.M=s.m/eps;s.pi=p**(b-1)
        s.da=((1-p**a)/(a*eps)-p**(a-1))/eps;s.db=((1-p**b)/(b*eps)-p**(b-1))/eps
        s.Delta=(1-rho)*s.da+rho*s.db;s.D1=(s.xi1-s.xip)/eps;s.e1=p**b+s.R*p**(b-1)
        s.W=(s.E-s.h)/eps
        s.u_a=ua(a);s.w=s.u_a*(a-1);s.t0=sqrt(s.u_a/(1-rho));s.h0=(1-s.u_a)/(a*s.t0)+(1-rho)*s.t0;s.la0=1/s.t0+s.va*s.t0
        s.b00=(1-s.u_a)/((1-rho)*s.t0)
    def Tlim(s):
        return log(s.R)/2-mpf(1)/2-1/(2*s.n**2)-log(s.n)-s.w/4
    def R0(s):
        return s.n**2*exp(1+s.w/2+1/s.n**2)
def eps_at(a,rho,b,kind,val,lo=None,hi=None):
    """가까운 가지에서 n = val 또는 T = val 인 eps (이분법). 구간 [lo, hi] 에서 단조 증가라고 보고 찾는다."""
    val=mpf(val);b=int(b)
    f=(lambda e:Q(a,rho,b,e).n-val) if kind=='n' else (lambda e:Q(a,rho,b,e).T-val)
    lo=mpf(lo) if lo else mpf(1)/b**mpf('.75');hi=mpf(hi) if hi else 3/sqrt(mpf(b))
    if f(lo)>0 or f(hi)<0:return None
    for _ in range(int(mp.prec)):
        mid=(lo+hi)/2
        if f(mid)<0:lo=mid
        else:hi=mid
    return hi
N=lambda x,k=5:mp.nstr(x,k)
