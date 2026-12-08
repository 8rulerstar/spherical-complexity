"""Correction for one-sided translation of the entire field law at fixed variance and gates."""
from channels import *
def correction(q,x,y,h,delta):
    """Upper relaxation by concavity in m for the fixed lambda,eta test."""
    eta,l=h
    assert eta<=0
    d=r*q*x/(1-q*q)
    for s in (1,-1):
        w=1+s*q
        E=s*m*x+r*(1+s*y)
        d+=(l*x*x+2*eta*s*x*E)/w
    return delta*max(I(0),-d.lower())
def ray(q,x,y,delta):
    Q=1-q*q;k=x*x/Q;b=y+q*k;S=(1-k)**2+b*b
    mu=m*k+2*r*x*(b-q)/Q-a
    if not S>0:return None
    d=r*q*x/Q-mu*k/S
    return delta*max(I(0),-d.lower())
