"""Diagnostic floating scan of the raw marked pair at both onset depths."""
import csv
import math
from pathlib import Path

import numpy as np
from scipy.optimize import brentq


def contact(p,c):
    b=1-c
    g=math.sqrt(c/2); A=2*c+p*b; B=2*c+p*(p-1)*b
    u=p*b/(2*c); m=2-p*b/A
    if u < p-3:
        E=2*g*(2+u)*(1+(p+2)*u/2+2*(p-1)*u*u/p)/((1+u)*(2+p*u))
    else:
        E=2*g*(1+1.5*u+u*u/p)/(1+u)
    return m,E,max(E,(2*math.sqrt(B)+(p-2)*g*m)/p)


def boundary(p):
    f=lambda u:.5*math.log1p(u)-(2*u+3*u*u+2*u**3/p)/(4*(1+u)**2)
    W=brentq(f,p-3,1e6)
    return p/(p+2*W)


def reduced(p,c,m,E,q):
    b=1-c; A=2*c+p*b
    y=math.sqrt(c/2)*m; z=E-y
    a=q**(p-2); x=q*q; H=2*c+p*b*a
    R=(1-a)/(1-x)
    L=p*b*R*(A+H)/A**2
    D=1+a*x
    T=H+p*b*R+2*c+p*(p-1)*b*a-x*(4*c/(1+x)+p*p*b*a*a/D)
    return (-.5*np.log1p(x*L)/x+y*y/(c*(1+x))+z*z*a/(b*D)
            -(2*y/(1+x)+p*z*a/D)**2/T)


if __name__ == '__main__':
    out=Path(__file__).with_name('scan.csv')
    with out.open('w') as f:
        writer=csv.writer(f);writer.writerow(['p','c','type','energy','q_max_raw','excess','q_max_scaled','max_scaled_by_q4'])
        for p in [*range(4,21),24,32,50,100]:
            star=boundary(p)
            q=np.r_[np.linspace(.002,.999,499),.99999]
            if p%2:q=np.r_[-q[::-1],q]
            for c in sorted(set([star+(1-star)*r for r in [.005,.05,.25,.5,.75,.95,.995]]+[x for x in [.65,.7,.8,.9] if x>star])):
                m,ea,em=contact(p,c)
                for tag,E in [('all',ea),('max',em)]:
                    a=reduced(p,c,m,E,q)
                    rate=a*q*q; scaled=a/(q*q)
                    i=rate.argmax(); j=scaled.argmax()
                    writer.writerow([p,c,tag,E,q[i],rate[i],q[j],scaled[j]])
    with out.open() as f:
        rows=list(csv.DictReader(f))
    for p in [4,5,6,7,8,10,12,16,20,32,50,100]:
        for kind in ['all','max']:
            values=[row for row in rows if int(row['p'])==p and row['type']==kind]
            print(p,kind,'grid with positive raw excess',
                  [(round(float(r['c']),4),round(float(r['q_max_raw']),3),round(float(r['excess']),6)) for r in values if float(r['excess'])>1e-9])
