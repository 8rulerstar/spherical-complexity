"""Quadrature of the four-spin bridge with and without full energy and variance gates."""
import csv
import math
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import quad
from scipy.special import ndtr
P=Path(__file__).absolute().parent
def normal(x,sigma):
    return np.exp(-.5*(x/sigma)**2)/(np.sqrt(2*np.pi)*sigma)
def stability_only(l):
    a=quad(lambda z:2*normal(z,1)*ndtr(-z-abs(l)),0,np.inf,epsabs=1.e-14)[0]
    return a*a
def full(l,e1,e2,eta,cap,N):
    low=max(2*(e1-eta)-l/2,2*(e2-eta)+l/2)
    high=min(2*(e1+eta)-l/2,2*(e2+eta)+l/2)
    if low>=high:return 0.
    g,w=leggauss(N);s=math.sqrt(.125)
    out=0.
    for node,weight in zip(g,w):
        m=(low+high)/2+node*(high-low)/2
        rad=min(math.sqrt(cap),max(0.,m-abs(l)/2))
        d=rad*g
        # Integrate the positive absolute values |Z1| and |Z2|, already
        # accounting for their four signs. Inner |Z2| integral is an erf.
        rr=np.maximum(0.,2*(cap-d*d))
        zmax=np.minimum(m+d-abs(l)/2,np.sqrt(rr))
        z=zmax[:,None]*(1+g[None,:])/2
        vlim=np.minimum(m-d[:,None]-abs(l)/2,np.sqrt(np.maximum(0.,rr[:,None]-z*z)))
        inner=(2*ndtr(2*vlim)-1)*normal(z,.5)
        zin=zmax*(inner@w)
        din=rad*np.dot(w,normal(d,s)*zin)
        out+=(high-low)*weight*normal(m,s)*din/2
    return out
def main():
    rows=list(csv.DictReader((P/'finite-check.csv').open()))
    for r in rows:
        l=float(r['L']);score=math.log(stability_only(l)/stability_only(0))-l*l/2
        assert abs(score-float(r['log_joint_over_joint0_lo']))<2.e-13
    print('direct Gaussian integral agrees on',len(rows),'stability pressure ratios')
    for centers in [(.70,.70,.03,.59),(.71,.69,.001,.5)]:
        print('depth windows and cap',centers)
        both=[]
        for l in (0.,.02,.04,.06,.08,.10,.121):
            lo=full(l,*centers,48);hi=full(l,*centers,96);both.append(hi)
            assert abs(lo-hi)<.002*max(1e-12,hi)
            print('L',l,'conditional full hard gate',format(hi,'.12g'))
        if centers[0]==centers[1]:
            assert all(a>b for a,b in zip(both,both[1:])) and both[-1]==0
        else:
            assert both[0]==0 and both[2]>1.e-9
if __name__=='__main__':main()
