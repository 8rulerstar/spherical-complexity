"""Compute joint differential entropies of transformed bins by quadrature."""
from pathlib import Path
import math,csv
import numpy as np
from scipy.integrate import quad
from scipy.optimize import root
from scipy.special import ndtr,ndtri
p=Path(__file__).absolute().parent
mu=1.5
def law(x,m,s):return math.exp(-.5*((x-m)/s)**2)
def moments(par):
    m,s=par
    u=[quad(lambda x: x**k*law(x,m,s),0,16)[0] for k in range(3)]
    return (u[1]/u[0]-mu,u[2]/u[0]-2.75)
def score(b):
    m,s=root(moments,[1.4,.8],tol=2e-12).x
    c=1-b/mu;mm=b+c*m;ss=c*s
    N=128;norm=quad(lambda x:law(x,mm,ss),b,20)[0]
    edges=[b,*[mm+ss*ndtri(ndtr((b-mm)/ss)+j/N*ndtr((mm-b)/ss)) for j in range(1,N)],np.inf]
    ent=[];mean=[];raw=[]
    for lo,hi in zip(edges,edges[1:]):
        def den(h):return N*law(h,mm,ss)/norm
        ints=[quad(lambda x:den(x)*x**k,lo,hi,epsabs=5e-13)[0] for k in range(3)]
        assert abs(ints[0]-1)<3e-12
        mean.append(ints[1]);raw.append(ints[2])
        ent.append(quad(lambda x:den(x)*(((x-mm)/ss)**2/2+math.log(norm/N)),lo,hi,epsabs=5e-13)[0])
    hi=np.array(mean);ui=np.array(raw);h=np.array(ent)
    weights=np.zeros((2,N,N))
    for r in csv.DictReader((p.parent/'pair-law'/'cells.csv').open()):
        i,j=int(r['i']),int(r['j']);weights[:,i,j]=weights[:,j,i]=int(r['agree']),int(r['disagree'])
    two=math.log(2)
    for f,r,z in zip(weights,(.83,-.83),(.7901,.3182)):
        z=b+c*z;w=(1+r)/2
        f=f/np.sum(f);xx=hi-z;ssq=ui-2*z*hi+z*z
        cross=(ssq[:,None]+ssq[None,:]-2*r*xx[:,None]*xx[None,:])/(2*(1-r*r))
        two+=w*(np.sum(f*(h[:,None]+h[None,:]-np.log(f)-cross)) - math.log(2*math.pi)-math.log1p(-r*r)/2 - math.log(w))-z*z/2
    return two-2*.01258870743324549247
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    for b,lo,hi in ((.001,.00050620654,.00050620816),(.002,-.00013878619,-.00013878457)):
        g=score(b);assert lo<g<hi;print('direct transformed-bin integration',b,g)
    d=5e-11;b=.001;mu=4*math.sqrt(3*d)/.16
    gap=(b/2-mu)**2/4+d*math.log(d)+(1-d)*math.log1p(-d)
    assert 8.1549e-9<gap<8.1551e-9
    print('conditional signed-support exponent slack',gap)
