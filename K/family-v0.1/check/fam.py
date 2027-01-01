"""공통: 혼합 t^a + c t^b (rho = cb/(a+cb)), T=0 인 p*, 한계 p_m (m sqrt B = 1)."""
import sys
import os;sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'E'))
from identities import Mix,data
from mpmath import mp,mpf,sqrt,findroot
def mix(a,rho,b):
    rho=mpf(rho);return Mix(a,b,rho*a/((1-rho)*b))
def pstar(xi,b):
    T=lambda p:data(xi,p)['T'];x=mpf(1)-mpf(1)/(50*b);prev=T(x)
    while True:
        y=1-(1-x)*mpf('1.02');cur=T(y)
        if prev<0<=cur:break
        x,prev=y,cur
    return findroot(T,(y,x),solver='anderson',tol=1e-30)
def pmarg(xi,ps):
    B=xi(2,mpf(1));g=lambda p:data(xi,p)['m']*sqrt(B)-1;lo=ps;hi=ps
    while g(lo)<0:lo=1-(1-lo)*mpf('1.05')
    return findroot(g,(lo,hi),solver='anderson',tol=1e-30)
