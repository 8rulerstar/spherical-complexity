"""[수치만] Scalar quadrature evaluation of the continuous witness from its histogram."""
import sys
sys.dont_write_bytecode=True
from pathlib import Path
from math import inf,exp,log,pi,sqrt
from scipy.integrate import quad
from scipy.optimize import root,brentq
from scipy.special import ndtr
from collections import defaultdict
import csv
here=Path(__file__).parent

def raw(x,x0,sig):
    return exp(-.5*((x-x0)/sig)**2)
def moments(params,e):
    x0,sig=params
    integrals=[quad(lambda x,k=k:x**k*raw(x,x0,sig),0,inf,epsabs=1e-12)[0] for k in range(3)]
    return integrals[1]/integrals[0]-2*e,integrals[2]/integrals[0]-(4*e*e+2-2*e)

def compute(e):
    n=128;q=.83
    mean,sigma=root(lambda x:moments(x,e),(1.45,.8),tol=1e-12).x
    assert max(abs(x) for x in moments((mean,sigma),e))<1.e-12
    norm=quad(lambda x:raw(x,mean,sigma),0,inf,epsabs=1.e-12)[0]
    def integrals(l,h):
        return [quad(lambda x,k=k:(x**k)*raw(x,mean,sigma)/norm,l,h,epsabs=2e-14)[0] for k in range(3)]
    bounds=[0.]
    def cum(x):return quad(lambda y:raw(y,mean,sigma)/norm,0,x,epsabs=2e-14)[0]
    for j in range(1,n):
        bounds.append(brentq(lambda x:cum(x)-j/n,bounds[-1],8,xtol=1e-14))
    bounds.append(inf)
    m=[];s=[];hcell=[]
    for l,h in zip(bounds,bounds[1:]):
        p,u,v=integrals(l,h);assert abs(p*n-1)<5e-12
        m.append(u/p);s.append(v/p)
        hcell.append(.5*(v/p-2*mean*u/p+mean**2)/sigma**2+log(norm/n))
    Hmu=log(n)+sum(hcell)/n
    single=log(2)-log(2*pi)/2+Hmu-(2-2*e)/2-e*e
    rows=list(csv.DictReader((here.parent/'pair-law/cells.csv').open()))
    two=log(2)
    for r,z,key in ((q,.7901,'agree'),(-q,.3182,'disagree')):
        w=(1+r)/2
        sizes=defaultdict(int)
        for a in rows:
            i,j,k=int(a['i']),int(a['j']),int(a[key])
            sizes[i,j]=sizes[j,i]=k
        units=sum(sizes.values())
        ent=cross=0.
        for (i,j),k in sizes.items():
            prob=k/units
            entropy=hcell[i]+hcell[j]-log(prob)
            qform=(s[i]+s[j]-2*z*(m[i]+m[j])+2*z*z-2*r*(m[i]-z)*(m[j]-z))/(1-r*r)
            logdensity=-log(2*pi)-log(1-r*r)/2-qform/2
            ent+=prob*entropy;cross+=prob*logdensity
        two+=-w*log(w)-z*z/2+w*(ent+cross)
    if e in (.72,.74,.75):
        bracket=next(i for i in csv.DictReader((here/'comparison.csv').open()) if float(i['e'])==e)
        assert abs(single-float(bracket['single_lo']))<2e-12 and abs(two-2*single-float(bracket['exact_law_and_four_excess_lo']))<2e-9
    elif e==.748917:
        assert -1e-6<two-2*single<0
    else:
        assert 0<two-2*single<1e-6
    print(e,'direct quadrature parent normal location, scale:',mean,sigma)
    print('one-site entropy:',Hmu,'single:',single,'pair:',two,'difference:',two-2*single)
if __name__=='__main__':
    for energy in [.72,.74,.75,.748917,.748918]:compute(energy)
