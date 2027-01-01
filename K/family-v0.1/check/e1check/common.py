"""공통: 정확한 자료 (u 를 dps 정밀도까지 푼다. identities.data 는 이분법 170회라 1e-51 까지만), 정확한 L2, 합성식 G."""
import sys
import os as _os;_ROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))+'/'
sys.path.insert(0,_ROOT+'E')
from identities import Mix,K,triple,theta
from mpmath import mp,mpf,log,sqrt,exp,expm1,findroot,matrix,lu_solve,det
def mix(a,rho,b):
    rho=mpf(rho);return Mix(a,b,rho*a/((1-rho)*b))
def data(xi,p):
    a,v,X,X1,B=xi(1,p),xi(2,p),xi(0,p),xi(0,mpf(1)),xi(2,mpf(1));th=X/(p*a)
    lo,hi=mpf(10)**-9,th/(1-th);F=lambda u:-log(u)-(1-u)-th*(1-u)**2/u
    for _ in range(int(mp.prec)+40):
        c=(lo+hi)/2
        if F(c)<0: lo=c
        else: hi=c
    u=lo;t=sqrt(p*u/a);m=(1-p)/((1-a)*t);be=(t-m)/(1-p);b0=(1-u)/(a*t)
    E=b0*X+be*(X1-X)+m;T=log(t/m)/2-be*(be*(X1-X)+m-a*t)/2
    return dict(u=u,t=t,m=m,be=be,b0=b0,E=E,T=T,h=b0*X+a*t,la=1/t+v*t,y=1/m+B*m)
def setup(a,rho,x,b,extra=80):
    x=mpf(x);mp.dps=int(float(x)*b**.5/2.3)*2+extra
    X=mix(a,rho,b);eps=x/sqrt(mpf(b));p=1-eps;D=data(X,p)
    D.update(X=X,eps=eps,p=p,a=a,b=b,rho=mpf(rho),x=x,R=b*eps,B=X(2,mpf(1)),v=X(2,p))
    D['n']=D['m']*sqrt(D['B']);D['w']=D['t']**2*D['v'];D['one']=K(X,[[sqrt(p)]],[D['h']],[D['la']])
    return D
def L2(D,q):
    return K(D['X'],triple(q,D['p']),[D['h'],D['E'],D['E']],[D['la'],D['y'],D['y']])-2*D['T']+D['one']
def mub(r,n):
    e=exp(-r);return -log(-expm1(-2*r))/2+(n+1/n)**2*e*(-expm1(-r))/(-expm1(-2*r)+2*r*e)
def G(c,D):
    return log(1-c*c)/2+D['w']/2*c*c/(1+c*c)+mub((1-c)*D['R'],D['n'])
