"""Compare with the replica (physics) quenched formula, Ros et al. 1804.02686 eqs (13),(14), k=p.
Their epsilon = -E/sqrt2, their r = p*rp/sqrt2. A valid upper bound must be >= the replica value if the latter is right."""
import numpy as np
from scipy.optimize import brentq
from spiked import expo,Phi
from field import expo_field
def quenched(m,p,rp,E):
    r=p*rp/np.sqrt(2); e=-E/np.sqrt(2); a=r*m**p; d=a/p+e
    def Q(q):
        D=(q**p-q*q)*(1-q**p)-p*q**p*(1-q)**2
        return .5*(np.log((1-q**(p-1))/(1-q))+q**(p-1)/(1-q**(p-1))+(m*m-q)/(1-q))+a*a/p*((1-q**p)*q*q/D+m**-2/(1-q**(p-1)))-2*a*d*q**(p+1)*(1-q)/D+d*d*(q**p-q*q-p*q**p*(1-q)**2)/D
    dQ=lambda q:(Q(q*(1+1e-5))-Q(q*(1-1e-5)))/(2e-5*q)
    g=np.concatenate([np.geomspace(1e-3,.1,60),np.linspace(.1,.97,160)[1:]]); v=[dQ(x) for x in g]
    qs=[brentq(dQ,g[i],g[i+1]) for i in range(len(g)-1) if v[i]*v[i+1]<0 and abs(v[i])<50 and abs(v[i+1])<50]
    c0=.5*np.log(np.e*(p-1))+Phi(E*np.sqrt(p/(p-1)))
    return [(q,c0-Q(q)) for q in qs]
if __name__=='__main__':
    print('  m    E   annealed  bound     replica stationary (q,value)')
    bad=0
    for m in (.2,.35,.5,.6):
        for E in (0,.4,.8,1.2,1.5):
            A=expo(m,0,3,0,1.5,E)[0]; U,x=expo_field(m,0,3,0,1.5,E); q=quenched(m,3,1.5,E); q1=m*m+(1-m*m)*x[3]**2
            print('%.2f %.1f %9.5f %9.5f  q1(bound)=%.3f '%(m,E,A,U,q1),[(round(a,3),round(b,5)) for a,b in q]);
