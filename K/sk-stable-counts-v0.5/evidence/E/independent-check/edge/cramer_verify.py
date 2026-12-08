"""Outward integral check of the unclipped cross-field multiplier."""
import csv, math
from fractions import Fraction as F
from flint import arb as A, acb, ctx
import saddles
from saddles import replay,alt
from cramer import stats
P=saddles.P
ctx.prec=148;ctx.cap=5

def moments(parameters,t):
    mu,vi,vc=parameters;t=A(t);R=A(5)
    assert t>=0 and R>mu
    def integrand(k):
        def f(x,analytic):
            middle=(x-mu)/(2*vi).sqrt()
            weight=(-x*x/(2*vc)).exp()*middle.erfc()/2
            return weight*2*((t*x).cosh() if k==0 else x*(t*x).sinh())
        return f
    slope=R/vc+(R-mu)/vi-t
    assert slope>0
    # For c>=R, Phi((mu-c)/sqrt(vi)) <= exp(-(c-mu)^2/(2vi)).
    endpoint=2*(t*R-R*R/(2*vc)-(R-mu)**2/(2*vi)).exp()
    tail=[endpoint/slope,endpoint*(R/slope+1/slope**2)]
    vals=[]
    for k in range(2):
        f=integrand(k)
        val=sum(acb.integral(f,A(i)/2,A(i+1)/2,rel_tol=1.e-12,abs_tol=1.e-13).real for i in range(10))
        vals.append(val+A(0).union(tail[k]))
    assert vals[0]>0
    return vals[0].log(),vals[1]/vals[0]

def sign(a,tar):
    if a>tar:return 1
    if a<tar:return -1
    raise ArithmeticError((a,tar))

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    e,p=F('.75'),F('.01')
    samples=list(csv.DictReader((P/'bridge-search.csv').open()))
    with (P/'bridge-certified.csv').open('w') as f:
        w=csv.writer(f);w.writerow(['q','block_corr','ell','target','eta_lower','eta_upper','bracket_radius','cost_lost_at_6_lo','cost_lost_at_6_hi'])
        for qt in ['-.98','.98']:
            q=F(qt);x,_=saddles.enclose(e,q,p,alt.block)
            for rho,z in [(q,x[0]),(-q,x[1])]:
                r=replay.rat(rho);par=stats(z,r,x[2],x[3])
                for ell in [F('.001'),F('.003')]:
                    case=next(s for s in samples if F(s['q'])==q and F(s['block_corr'])==rho and F(s['ell'])==ell)
                    target=replay.rat(2*ell/(1+rho));radius=6
                    _,at6=moments(par,6)
                    while sign(moments(par,radius)[1],target)<0:radius*=2
                    assert radius==int(case['adaptive_radius'])
                    approx=F(case['gamma_star'])
                    low=(approx*10**6).__floor__()-2;high=low+5
                    lo,hi=A(low)/10**6,A(high)/10**6
                    assert moments(par,lo)[1]<target<moments(par,hi)[1]
                    if at6<target:
                        ell6=moments(par,6)[0];zlo,dlo=moments(par,lo)
                        loss=(lo-6)*target-zlo+ell6
                        # Concavity of the objective locates its maximum between the trial and its tangent.
                        cost=loss.union(loss+(hi-lo)*(target-dlo))
                        assert cost>0
                    else:
                        assert at6>target and hi<6
                        cost=A(0)
                    if rho<0 and ell==F('.003'):
                        assert cost>A('1.95') and lo>24 and at6<target
                        print('FAIL constrained to radius 6:',qt,'gamma=6 has mean',at6,'< target',target,'per-row cost loss',cost,flush=True)
                    w.writerow((qt,str(rho),str(ell),str(target),str(F(low,10**6)),str(F(high,10**6)),radius,*saddles.bounds(cost)))
                    print(qt,rho,ell,'eta',lo,hi,'cap',radius,'loss',cost,flush=True)
