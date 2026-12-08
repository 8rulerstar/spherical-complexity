"""[수치만] Different integrator and stationarity test. The derivative of the original scalar
potential at fixed five coordinates gives depth, all five coordinate derivatives vanish.
"""
from functools import lru_cache
import numpy as np
from scipy.integrate import quad
from scipy.special import roots_hermitenorm,log_ndtr,logsumexp

b,bw=roots_hermitenorm(40)
bw/=np.sqrt(2*np.pi)

def action(x,y):
    q,k,l,s,m=x;d=1-q;c=s*s+l*l/q
    def integrand(a):
        w=np.sqrt(q)*a; v=l*a/np.sqrt(q)+s*b
        up=(w+k-l+y*d)/np.sqrt(d); un=(-w+k-l+y*d)/np.sqrt(d)
        lp=-w*w/(2*d)-(k-l)*w/d+v+up*up/2+log_ndtr(up)
        lm=-w*w/(2*d)+(k-l)*w/d-v+un*un/2+log_ndtr(un)
        L=np.logaddexp(lp,lm)
        return np.sum(bw*(L if m==0 else np.exp(m*L)))*np.exp(-a*a/2)*np.sqrt(2/np.pi)
    z,est=quad(integrand,0,16.,points=[.25,.5,1,2,4,8],epsabs=1e-13,epsrel=1e-13)
    return -k*k/2-y*k-y*y/4-(k-l)**2/(2*d)-c/2+(1-m)/2*(l*l+q*c+2*y*q*l+y*y*q*q/2)+(z if m==0 else np.log(z)/m)

def derivative(f,t,step):return (f(t-2*step)-8*f(t-step)+8*f(t+step)-f(t+2*step))/(12*step)

for y,q,k,l,b0,m,e0,s0 in [
    (3.12540919575557346,.82889116177406643,.07169210719067624,-.005565140172442277,.009730986951943444,.18489432769118106,.763,.007737338),
    (2.020185515828380,.59667888099313174,.10851287749146460,-.006726118211591161,.006760086340024494,0,.763,.015169939165),
    (4.013301401907321,.87527660661867539,.05303849863788199,-.003472684714440933,.007106563990182288,.15628775523349005,.76520354082567,0),
    (3.5,.85194935089228533,.06278479997349852,-.004543381820878052,.008546130682812852,.17189357680954578,.764145158,.003956667)]:
    x=np.array([q,k,l,b0,m]);f=action(x,y)
    e=derivative(lambda yy:action(x,yy),y,.0004);sigma=f-y*e
    grad=[]
    for j in range(4 if m==0 else 5):
        unit=np.eye(5)[j];grad.append(derivative(lambda t:action(x+t*unit,y),0,.000065))
    print('y',y,'depth',e,'complexity',sigma,'max|gradient|',max(map(abs,grad)))
    assert abs(e-e0)<6e-10 and abs(sigma-s0)<9e-10 and max(map(abs,grad))<3e-10
    wrong=x.copy();wrong[1]+=.001
    wrong_d=derivative(lambda t:action(wrong+t*np.eye(5)[1],y),0,.000065)
    assert abs(wrong_d)>1e-5
    print('mutated k, stationarity residual',wrong_d)
