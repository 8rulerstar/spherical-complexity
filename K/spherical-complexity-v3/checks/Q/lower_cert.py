"""Directed certificates for angular shells at three fixed depths. Run with python -B."""
from fractions import Fraction as Fr
from pathlib import Path
import sys
import json
from math import sqrt
import numpy as np
from flint import arb, acb, ctx
from lower_bands import dual_angles

root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent/'P'))
from fixed_cert import remote,cover
ctx.prec=120
b=arb(3)/10; c=arb(7)/10; g=(c/2).sqrt(); B=arb(52)/5
A=arb(16)/5
# E, background k, edge mass, cap radii in sqrt(2-x), relative cap weights, bridge.
TRIALS=json.loads((root/'lower_trials.json').read_text())
def ball(q):
    q=Fr(q);return arb(q.numerator)/q.denominator
def integrate(fun,l,r):
    z=acb.integral(fun,l,r,abs_tol=arb('1e-32'),rel_tol=arb('1e-32'))
    assert z.imag.contains(0) and z.real.rad()<arb('1e-27'),z
    return z.real
class Trial:
    def __init__(self,data):
        e,k,alpha,radii,weights,r=data
        self.data=data
        self.E=ball(e); self.r=Fr(r); self.k=k=ball(k)
        self.al=alpha=ball(alpha); d=1-k
        self.rads=list(map(Fr,radii))
        self.T=T=list(map(ball,self.rads)); self.ws=ws=list(map(ball,weights))
        assert (sum(ws)-1).contains(0)
        def density(t,ana):return t*t*(4-t*t).sqrt(analytic=ana)/arb.pi()
        m=[]
        for rad in T:
            m.append([integrate(lambda t,an: density(t,an)*t**(2*j),0,rad) for j in range(3)])
        self.ht=ht=[alpha*w/mm[0] for w,mm in zip(ws,m)]
        dy=(1-alpha)*d+sum(a*mm[1] for a,mm in zip(ht,m))
        self.a=2-dy
        v=(1-alpha)*(d+d*d)+sum(a*mm[2] for a,mm in zip(ht,m))-dy*dy
        ent=(1-alpha).log()+d.log()-(1+k*k)/2
        m1=(1-alpha)**2*d*d/(1-k*k)
        for j,(l,r) in enumerate(zip([arb(0)]+T[:-1],T)):
            add=sum(ht[j:])
            ent+=integrate(lambda t,an:density(t,an)*(1+add*t*t*(d*d+k*t*t)/((1-alpha)*d)).log(analytic=an),l,r)
            m1+=integrate(lambda t,an:density(t,an)*add*(2*(1-alpha)*d*t*t/(d*d+k*t*t)+add*t**4),l,r)
        x=(6*self.E-4*g*self.a)/B.sqrt()
        assert abs(x)<2
        omega=x*x/4-arb(1)/2
        self.J=(1+(B/(6*b)).log())/2+omega-(self.E-g*self.a)**2/(2*b)-c*v/(6*b)+ent/2
        self.F=(1+(B/A).log())/2+omega-self.a**2/4-(self.E-g*self.a)**2/(2*b)
        self.m1=m1
        R=self.E+g*self.a-4*g
        assert R>0
        self.k0=R*R/b;self.p1=4*g*R/b;self.p2=4*g*g/(6*b);self.c2=4*g*g*5/(6*b)
        self.Q=(2/arb.pi()+(2/arb.pi()).sqrt())*((1-alpha)/d+sum(h*t*t for h,t in zip(ht,T)))
    def numeric(self):
        return [float(self.k),float(self.al),*np.log([float(i) for i in self.T]),*(float(x) for x in self.ws[:-1]),float(self.r)]

def prep(trial,sub=50):
    # Exact rational t partition; points 0..2 are independent of q. Resolve all density jumps.
    l_min=Fr(1,2**30)
    edges=sorted(set([Fr(0),Fr(2),*trial.rads]+[(Fr(2)**i)*(1+Fr(j,sub)) for i in range(-30,1) for j in range(sub)]))
    assert edges[0]==0 and edges[-1]==2 and edges[1]==l_min
    bins=[]; d=1-trial.k
    for l,u in zip(edges[1:-1],edges[2:]):
        al,au=ball(l),ball(u)
        height=sum((h for R,h in zip(trial.rads,trial.ht) if u<=R),arb(0))
        assert not any(l<R<u for R in trial.rads)
        upper_f=(1-trial.al)*d/(al*al*(d*d+trial.k*al*al))+height
        # Integral of t^2 dt is exact. The square-root factor decreases.
        upper_mass=(au**3-al**3)/3*(4-al*al).sqrt()/arb.pi()
        bins.append((upper_mass,upper_f,trial.p1*au**2+trial.p2*au**4))
    z=ball(l_min)
    central_mass=(2/arb.pi())*((1-trial.al)/d*z+sum(trial.ht)*z**3/3)
    return bins,central_mass,trial.p1*z*z+trial.p2*z**4

def certificate(data):
    o=Trial(data); e=data[0];n=len(o.T)+1
    # q near 0 is absorbed by the profile envelope. y^2 f <= 4 y f gives M2<=4M1.
    cut=Fr(1,512); qcut=ball(cut)
    m1=o.m1.sqrt()
    near=o.Q**3*(qcut**7/(2*(1-qcut**10))+o.k0*qcut**3)+(o.p1+4*o.p2)*m1*o.Q**(arb(3)/2)*qcut**(arb(7)/2)+o.c2*o.m1*qcut**4
    assert near<arb('.49')
    bins,centr,pcentr=prep(o,sub=300 if e=="1.66" else 50)
    qnodes=np.geomspace(float(cut),float(o.r),480)
    gamma=dual_angles(float(e),o.numeric(),qnodes)[-1]
    assert min(gamma)>0
    def local(qb,point=False):
        l,u=qb.lower(),qb.upper()
        qstar=float((l+u)/2)
        # Any real dual tilt is valid. This double approximation is converted to an exact dyadic input.
        tau=ball(Fr.from_float(float(np.interp(np.log(qstar),np.log(qnodes),gamma))))
        lam=(arb(1)/2-o.c2*o.m1*u**4).lower()
        assert lam>0 and tau>0
        u5=u**5
        k0=-(-u**10).log1p()/2+o.k0*u**6
        ans=k0-tau*l+centr*(tau+u5*pcentr)
        for mass,f,P in bins:
            arg=(tau+u5*P)*f
            H=(arg*arg+lam*lam).sqrt()
            # Legendre transform = h*x + lambda log(1-x^2), x=h/(lambda+hypot(lambda,h)).
            ans+=mass*(arg*arg/(lam+H)-lam*(arg*arg/(2*lam*(lam+H))).log1p())
        return ans
    cuts=cover(cut,o.r,local,arb('-1e-17'))
    assert cuts[0],cuts
    far=lambda x:remote(x,o.E,o.a,2*(o.F-o.J))
    rr=cover(o.r*o.r,Fr(1),far,arb('-0.000001'))
    assert rr[0],rr
    # A point evaluation of the same raw certificate expression, using an active energy window.
    test=ball(o.r*o.r)
    witness=far(test)
    assert witness>arb('-.002') and witness<arb('-1e-6')
    print(e,n,'J',o.J.str(26),'a',o.a.str(16),'L cells',cuts[1],cuts[2].str(6),'far cells',rr[1],rr[2].str(6),'failed -.002 at q',str(o.r),witness.str(13),flush=True)
    return o.J

if __name__=='__main__':
    from argparse import ArgumentParser
    cli=ArgumentParser();cli.add_argument('--row',type=int)
    args=cli.parse_args()
    ids=range(len(TRIALS)) if args.row is None else [args.row]
    floors=['.06083513805905926079517','.06083521705853983125104','.04062632738097540021693',
            '.04062800340176744731489','.01957284419973657620522','.01957565125181155822820']
    for i in ids:
        rate=certificate(TRIALS[i])
        assert rate>ball(floors[i]) and rate<ball(floors[i])+arb('1e-23')
