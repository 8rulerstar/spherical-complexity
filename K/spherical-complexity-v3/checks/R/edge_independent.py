"""Direct conditional Gaussian regression and angular quadrature in floating point."""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

A=3.2
B=10.4
p=6
b=.3
g=np.sqrt(.35)
s=9/16

def calculate(E):
    def derivative(a):
        y=(a-(2-s))/s
        return -4*g*(6*E-4*g*a)/(2*B)-a/2+g*(E-g*a)/b-y*y/(2*s*(1-y))
    a=brentq(derivative,1.45,1.55,xtol=1e-15)
    beta=7/9
    q=(1-beta*(2-a))**2/(2-a)
    m=1-(2-a)/(1-beta*(2-a))
    z=np.array([1.,0.,0.])
    def frame(x):
        r=np.sqrt(m)
        u=np.sqrt([m,(1-m)/2,(1-m)/2])
        vals=np.array([2.,x,2*(a-2*m)/(1-m)-x])
        cov=p*b*(np.eye(3)+(p-1)*np.outer(u,u))
        h=p*b*r**(p-1)*z
        cov=np.block([[cov,h[:,None]],[h[None,:],np.array([[b]])]])
        gradcross=p*b*(r**(p-1)*np.eye(3)+(p-1)*r**(p-2)*np.outer(u,z))
        joint=np.column_stack((gradcross,p*b*z))
        target=np.append(p*(E-g*a)*u-2*g*(vals-a)*u,0)
        post=joint@np.linalg.solve(cov,target)
        return post[1]/(r**5*u[1])+2*g*x
    C=frame(0.)
    assert abs(C-frame(1.1))<1e-13
    w=m**5*(C-4*g)**2/(p*b*q)
    charge=0.
    for j in range(1,16):
        # theta parametrizes x=2cos(theta) directly.
        t1,t2=np.sqrt(w)*j/16,np.sqrt(w)*(j+1)/16
        lo,hi=2*np.arcsin(t1/2),2*np.arcsin(t2/2)
        def density(th): return 2*np.sin(th)**2/np.pi
        P=quad(density,lo,hi,epsabs=1e-25)[0]
        def signal(th):
            y=4*np.sin(th/2)**2
            return m**5*(C-4*g+2*g*y)**2*density(th)/(y*(q+beta*y))
        v=quad(signal,lo,hi,epsabs=1e-24)[0]
        charge+=max(0,np.sqrt(v)-np.sqrt(p*b*P))**2/(2*p*b)
    return C,charge

if __name__=='__main__':
    for E, pin,charge in [(1.6,2.998357947479,9.80815155432e-10),
                           (1.63,3.259522134619,7.44948773099e-8),
                           (1.66,3.514957923847,1.08534578877e-6)]:
        c,d=calculate(E)
        assert abs(c-pin)<1e-12 and abs(d-charge)<2e-11*charge
        print(f'{E:.2f}: direct regression C={c:.14g}, angle integral cost={d:.14g}')
