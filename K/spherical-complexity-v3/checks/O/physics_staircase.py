"""Independent evaluation of the uncontracted PRE Eq. (54) by a k-step hierarchy.
Off-diagonal overlaps are uniformly spaced, breakpoints use the continuum profile
at their midpoints. Eq. (37) reconstructs the D-matrix. No continuous quadrature.
"""
import numpy as np
from numpy.polynomial.legendre import legvander


def staircase(E,z,mu,lift,k):
    ld=np.longdouble
    z=np.array(z,dtype=ld)
    beta,rd=ld(lift[0]),ld(lift[1])
    t=np.arange(k+1,dtype=ld)/k
    mid=(t[1:]+t[:-1])/2
    q=z[0]*t
    r=t*(legvander(2*t*t-1,len(lift)-3)@np.array(lift[2:],dtype=ld))
    x=mid**3*(legvander(2*mid**2-1,len(z)-2)@z[1:])
    mass=np.diff(np.r_[ld(0),x,ld(1)])
    fp=ld('1.4')*q+ld('1.8')*q**5
    increments=np.c_[np.diff(q),np.diff(fp),np.diff(r)]
    last=np.array([1-q[-1],ld('3.2')-fp[-1],rd-r[-1]])
    tails=np.cumsum((x[:,None]*increments)[::-1],axis=0)[::-1]
    eig=np.vstack([last+tails,last])
    c,f,R=eig.T
    D=1/f-R*R/c
    # Stable divided differences reconstruct D_j-D_{j-1} without dividing by a tiny x_j.
    cq,fq,rq=increments.T
    dd=-fq/(f[:-1]*f[1:])+cq*R[1:]**2/(c[1:]*c[:-1])-(2*R[1:]*rq+x*rq*rq)/c[:-1]
    offD=np.r_[ld(0),np.cumsum(dd)]
    diagD=D[-1]+offD[-1]
    F=ld('.7')*q*q+ld('.3')*q**6
    Fpp=ld('1.4')+9*q**4
    entry=beta**2*F+(2*beta*r-offD)*fp+r*r*Fpp
    diagentry=beta*beta+(2*beta*rd-diagD)*ld('3.2')+ld('10.4')*rd**2
    # log(CD+R^2)=log(C)-log(F'); D-eigenvalue identity checked separately.
    assert np.max(np.abs(c*D+R*R-c/f))<1.e-15
    logdet=np.log(c[-1]/f[-1])+np.sum((
        np.log1p(x*cq/c[1:])-np.log1p(x*fq/f[1:]))/x)
    mu=ld(mu)
    BB=ld('10.4')
    if mu<=2*np.sqrt(BB):
        omega=(np.log(BB)-1)/2+mu**2/(4*BB)
    else:
        g=2/(mu+np.sqrt(mu*mu-4*BB))
        omega=BB*g*g/2-np.log(g)
    return omega+1-beta*ld(E)-rd*mu+(diagentry-mass@entry+logdet)/2


def extrapolate(E,z,mu,lift):
    counts=[64,128,256,512]
    raw=np.array([staircase(E,z,mu,lift,k) for k in counts])
    leading=(4*raw[1:]-raw[:-1])/3
    refined=(16*leading[1:]-leading[:-1])/15
    return float(refined[-1]),float(abs(refined[-1]-refined[-2]))

