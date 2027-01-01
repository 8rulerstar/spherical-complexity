"""공통 (t0end): 정확한 자료 (u 를 정밀도만큼 푼다, e1check/common.py), 가까운 가지에서 T = 목표, n = 목표인 eps 찾기."""
import sys
import os as _os;_ROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))+'/'
R_=_ROOT
sys.path.insert(0,R_+'e1check');sys.path.insert(0,R_+'E')
from common import mix,data,mub
from identities import K,triple,theta
from mpmath import mp,mpf,sqrt,log,matrix,inverse,exp,expm1
def wa(a):
    """w = u_a (a-1), 순수 a-스핀 상수."""
    a=mpf(a);lo,hi=mpf(10)**-12,1/(a-1);F=lambda u:-log(u)-(1-u)-(1-u)**2/(a*u)
    for _ in range(200):
        c=(lo+hi)/2
        if F(c)<0:lo=c
        else:hi=c
    return lo*(a-1)
def nT(X,eps):
    d=data(X,1-eps);return d['m']*sqrt(X(2,mpf(1))),d['T']
def near_eps(X,b,kind,val):
    """가까운 가지 (eps = x/sqrt b, x 를 작은 쪽에서 키움) 에서 kind ('T' 또는 'n') 가 val 을 처음 위로 넘는 eps."""
    mp.dps=40;val=mpf(val);i=1 if kind=='T' else 0;sb=sqrt(mpf(b))
    xs=[mpf(10)**(mpf(j)/40-3) for j in range(0,150)]   # x: 1e-3 ... 5
    prev=None
    for x in xs:
        e=x/sb
        if e>=mpf('.5'):break
        f=nT(X,e)[i]-val
        if prev is not None and prev[1]<0<=f:
            lo,hi=prev[0],e
            for _ in range(90):
                mid=(lo+hi)/2
                if nT(X,mid)[i]-val<0:lo=mid
                else:hi=mid
            return hi
        prev=(e,f)
    return None
def setdps(b,eps,extra=90,mult=1):
    mp.dps=40;mp.dps=int(float(-b*log(1-eps)/log(10))*mult)+extra
def G(c,w,R,n):
    return log(1-c*c)/2+w/2*c*c/(1+c*c)+mub((1-c)*R,n)
