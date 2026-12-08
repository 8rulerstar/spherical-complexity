"""Independent comparisons of the exact local maximum threshold and its ground bound."""
import csv
from math import sqrt, log
from pathlib import Path
from scipy.integrate import quad
import independent as base

def check():
    count=0
    for p in (4,5,6,9,16,33,100,300):
        for fraction in (.025,.20,.83,1.0):
            k=p-2
            u=(p-3)*fraction
            root=sqrt(1+(p-1)*u)
            j=(2+u)/(2*(1+u))
            dj=-1/(2*(1+u)**2)
            forced=(root-1)**2*(k-root)*(root**2+k*root+2*k)/(2*root*(root**2+k)**2)
            assert abs(forced-(1/root-j-k*u*dj))<1e-13
            c=p/(p+2*u)
            g=sqrt(c/2); h=k*g; A=2*c+p*(1-c); B=2*c+p*(p-1)*(1-c)
            et=base.et_stationary(p,c)[0]
            max_t=(2*sqrt(B)+h*(2-p*(1-c)/A))/p
            L=quad(lambda t:sqrt(1+(p-1)*u*t**k),0,1,epsabs=1e-13)[0]
            assert L*sqrt(2*c)>max_t>=et-5e-12
            wrong= (2*sqrt(B)+h*(2+p*(1-c)/A))/p
            if (p,fraction)==(6,.2):
                assert not L*sqrt(2*c)>wrong
            count+=1
    print(count,'angular integrals and cutoff stationarity comparisons passed.')
    print('Changed sign of conditional-column term fails at p=6, u=.6.')
if __name__=='__main__':check()
