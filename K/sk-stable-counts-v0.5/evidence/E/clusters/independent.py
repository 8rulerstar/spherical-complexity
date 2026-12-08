"""Direct quadrature of tilted local-field densities without a truncated-normal formula."""
from pathlib import Path
import csv,math
import numpy as np
from scipy.integrate import quad
from scipy.optimize import root,brentq
D=Path(__file__).absolute().parent
def normal(x):return math.exp(-x*x/2)/math.sqrt(2*math.pi)
def check(e,b,slack):
    target=2*e;v=2-target-slack;raw=target**2+v
    def density(x,z,l,g):
        return math.exp(-.5*(x-z)**2+l*x+g*x*x)/math.sqrt(2*math.pi)
    def ints(l,g):
        return [quad(lambda x: x**j*density(x,e,l,g),b,14,epsabs=1e-12)[0] for j in (0,1,2)]
    def residual(t):
        z,m,M=ints(*t);return [m/z-target,M/z-raw]
    x=root(residual,[1.,-.4],tol=2e-12).x
    assert max(abs(i) for i in residual(x))<1e-11 and x[1]<0
    l,g=x
    def norm(z):
        return quad(lambda h:density(h,z,l,g),b,16,epsabs=1e-12)[0]
    s=math.log(2)+math.log(norm(e))-e*e/2-l*target-g*raw
    return s,norm
def sign(b,d):
    return b*b/16+d*math.log(d)+(1-d)*math.log1p(-d)-d*math.log(2)
def main():
    for row,im in zip(csv.DictReader((D/'pruning.csv').open()),(2.44,3.27,3.85)):
        e=float(row['e']);d=float(row['delta'])
        s,norm=check(e,0,0);assert abs(s-float(row['J_lo']))<3e-13
        ihi=max(norm(z)/math.sqrt(.98) for z in np.linspace(e-.1,e+.1,80))
        assert ihi<im
        def g(rad):
            mass=quad(lambda x:2*x*normal(x),0,3,epsabs=1e-14)[0]
            c=normal((.85+3*math.sqrt(rad))/math.sqrt(.97))*mass/im
            return (1-rad)*c+math.sqrt(rad)*(math.log(rad)-2.2)
        assert abs(g(d)-float(row['gap_per_sqrt_delta_lo']))<1e-14 and g(.00015)<0
        print('quadrature',e,s,'sqrt delta gap',g(d),'altered',g(.00015))
    for b in (.01,.093,.00999,.09299):
        d=brentq(lambda x:sign(b,x),1e-12,.01,xtol=1e-19)
        print('margin',b,'uniform geometric radius boundary',d)
    cells=list(csv.DictReader((D/'dual.csv').open()))
    for e in (.72,.74):
        for b in (.01,.093):
            s,norm=check(e,b,.001)
            ref=next(r for r in cells if float(r['q'])==0 and float(r['e'])==e and float(r['b'])==b)
            assert abs(float(ref['single'])-s)<4e-13
            print('independent margin family',e,b,s)
    s,_=check(.75,.093,.0001);assert abs(s-.0028490968451405893)<4e-13
    print('independent positive rate',.75,.093,s)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    main()
