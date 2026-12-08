"""Directed band-mass, angular and variance comparison for e=.75."""
from pathlib import Path
import csv
import sys
import importlib.util
from fractions import Fraction as F
from flint import arb as A, acb as C, ctx

def load_source(name,path):
    spec=importlib.util.spec_from_file_location(name,path)
    mod=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod

here=Path(__file__).parent
params=load_source("angle_source",here.parent/"directions"/"verify.py")
ctx.prec=110
energy=sys.argv[1] if len(sys.argv)==2 else '.75'
assert energy in ('.74','.75')
other=energy=='.74'
m,d,u,a,t,v0,_,_=params.parameters(A(energy))
k=A(2);band=A('.003' if other else '.005');cut=A('.1238' if other else '.11867');pi=A.pi()
def rational(x):
    return A(x.numerator)/x.denominator
def ball(pair):
    l,h=pair
    return rational(l).union(rational(h))
def hi(x):
    return x.upper()
def lo(x):
    return x.lower()
def pos(x):
    return max(A(0),lo(x))
def rho_loss(rho):
    if rho==1:return A(2)/3*(1+2*A(2).log())
    r=rho.sqrt()
    return A(2)/3*(rho*r*((1+r)/(1-r)).log()+ (-rho).log1p()+rho)
rhos=[A(x) for x in ('.3','.5','.7','.8','.9','.95','.99','1')]
constants=[band*band.sqrt()*rho_loss(r)/pi for r in rhos]
taus=[A(x) for x in ('.01','.02','.03','.05','.08')]
def common():
    rad,tau,gamma=map(A,('.0135','.0316','-.00873') if other else ('.0166','.045','-.0125'))
    var=1/(1-2*gamma)
    mu=(-k*k*var/2).exp()
    spread=(1+(-2*k*k*var).exp())/2-mu**2
    lg=-gamma-(1-2*gamma).log()/2-tau*mu+spread*((2*tau).expm1()-2*tau)/4
    entropy=2*band*band.sqrt()/(3*pi)*(1+2/rad).log()
    interpolation=k*(1+k)*(A('1.001')*rad)**2/2
    exponent=lg+tau*(cut+interpolation)+entropy
    assert exponent<0
    assert lg+tau*(cut+A('.0002')+interpolation)+entropy>0
    print("common band bad-event exponent upper",hi(exponent),"increased cutoff rejected")
def vari(v):
    delta=v-v0
    gap=max(A(0),lo(delta),lo(-delta))
    left=min(lo(v/d),lo(v0/d))
    return pos((1-1/(left*left))*(gap/d)**2/4)
def spectral(v,p):
    r=m-v/d
    pv=1-d/(1-r)
    cap=d/(1-r)**2
    reg=d*band.sqrt()*(4-band).sqrt()/(((1-r)**2+r*band)*pi)
    vals=[A(0)]
    for rho,cost in zip(rhos,constants):
        th=rho*band/cap
        vals.append(lo((th*(pv+reg-p)+th**2*(1-p)**2/2-cost)/2))
    return max(vals)
def rows(v,p,h):
    sr=p.sqrt(); sc=sr*h/v
    cc=(1-p*(1+h*h/v)).max(0)
    mean=sr*(1-h*m/v)+sc*t/a.sqrt()
    cov=sc/a
    variance=cc+sc*sc/a
    gains=[A(0)]
    for tau in taus:
        for gt,bt in ((0,0),(A('.15'),A('.31'))):
            gam,bet=gt*tau,bt*tau
            den=1-2*gam*variance
            lin=bet+2*gam*mean
            my=mean+variance*lin/den
            mh=t/a.sqrt()+cov*lin/den
            vh=1/a+2*gam*cov**2/den
            sh=mh/vh.sqrt()
            normal=params.cdf(sh)
            mg=-gam+bet*(mean-sr)+gam*mean**2-den.log()/2+variance*lin**2/(2*den)+(normal/params.cdf(t)).log()
            def cf(x):
                ang=x*my
                mod=(-(x*x)*variance/(2*den)).exp()
                return mod*(C(0,ang).exp()*params.cdf(C(sh,x*cov/(den*vh.sqrt())))).real/normal
            x1,x2=cf(k),cf(2*k)
            spread=(1+x2)/2-x1**2
            gain=tau*(cut-x1)-mg-spread*((2*tau).expm1()-2*tau)/4
            gains.append(lo(gain))
    return max(gains)
def cover(goal):
    hbox=(F('.517'),F('.52')) if other else (F('.495'),F('.5'))
    initial=[(F('.62'),F('.705')),(F(0),F(1)),hbox]
    assert vari(A('.62'))>goal and vari(A('.705'))>goal
    stack=[initial]; leaves=0; count=0; best=A(1); total=F(0)
    while stack:
        box=stack.pop()
        v,p,h=map(ball,box)
        count+=1
        assert count<2000000
        # Entire boxes may be physically impossible, with projection length above one.
        false=lo(p*(1+h*h/v))>1
        gain=vari(v)+spectral(v,p)
        if not false and gain<=goal and p>0:
            gain+=rows(v,p,h)
        if false or gain>goal:
            leaves+=1
            total+=(box[0][1]-box[0][0])*(box[1][1]-box[1][0])*(box[2][1]-box[2][0])
            if not false:best=min(best,lo(gain))
            continue
        widths=[float(j-i)*w for (i,j),w in zip(box,(2.,1.,1.5))]
        dim=widths.index(max(widths))
        l,r=box[dim]; mid=(l+r)/2
        assert float(r-l)>2e-9
        for sub in ((l,mid),(mid,r)):
            child=box.copy();child[dim]=sub;stack.append(child)
    assert total==F('.085')*(hbox[1]-hbox[0]) and count==2*leaves-1
    print("covered rational volume",total,"leaves",leaves,"nodes",count,"least certified local loss",best)
    return leaves
def point(v,p,h):
    return vari(v)+spectral(v,p)+rows(v,p,h)
if __name__=="__main__":
    if not __debug__:raise RuntimeError("Enable assertions")
    common()
    coords=('.6621','.29336','.52') if other else ('.6533','.3301','.5')
    mutation=point(*map(A,coords))
    threshold='.00017' if other else '.00029'
    assert mutation<A(threshold),mutation
    print('same bound at shifted claim',threshold,'FAIL',mutation,flush=True)
    target=A('.00013' if other else '.00025')
    nleaf=cover(target)
    base=next(row for row in csv.DictReader((here.parent/"spectral"/"bounds.csv").open())
              if F(row['energy'])==F(energy))
    upper=A(base['functional_hi'])-target
    assert nleaf==(23216 if other else 123618)
    assert upper<A('.05527275' if other else '.041752495')
    print('certified decrement',target,'fixed-depth',energy,'upper',upper,flush=True)
