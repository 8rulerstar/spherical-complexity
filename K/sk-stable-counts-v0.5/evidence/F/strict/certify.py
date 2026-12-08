"""Directed common spectral-band witnesses at five fixed SK energy depths."""
from fractions import Fraction
from pathlib import Path
import csv
import sys

from flint import acb, arb, ctx

ctx.prec = 145
HERE = Path(__file__).resolve().parent
EBASE = HERE.parents[1]/"E"/"active-goal"
sys.path.insert(0, str(EBASE/"directions"))
from verify import parameters

ctx.prec = 145


def cdf(x):
    return (-x/arb(2).sqrt()).erfc()/2


def rat(x):
    return arb(x.numerator)/x.denominator


def ball(lo, hi):
    return rat(lo).union(rat(hi))


def common_bad_exponent(row, cut):
    b, k, r, tau, gamma = (arb(row[key]) for key in ("band", "frequency", "radius", "tau", "gamma"))
    var = 1/(1-2*gamma)
    mu = (-k*k*var/2).exp()
    spread = (1+(-2*k*k*var).exp())/2-mu**2
    log_mgf = -gamma-(1-2*gamma).log()/2-tau*mu + spread*((2*tau).expm1()-2*tau)/4
    beta = 2*b*b.sqrt()/(3*arb.pi())
    delta = k*(k+1)*(arb("1.001")*r)**2/2
    assert 2*(r/2).asin() < arb("1.001")*r
    return log_mgf+tau*(cut+delta)+beta*(1+2/r).log()


class Loss:
    def __init__(self, row):
        self.m,self.d,_,self.a,self.t,self.vstar,_,_ = parameters(arb(row["energy"]))
        self.b = arb(row["band"])
        self.cut = arb(row["cut"])
        self.k = arb(row["frequency"])
        self.tail = self.b**arb("1.5")*2*(1+2*arb(2).log())/(3*arb.pi())
        self.root_a = self.a.sqrt()
        self.z = cdf(self.t)
        self.root_band = (self.b*(4-self.b)).sqrt()

    def variance(self, v):
        distance = abs(v-self.vstar)
        xmin = v.min(self.vstar)/self.d
        return (1-1/xmin**2)*(distance/self.d)**2/4

    def extra_spectral(self, v, p):
        r=self.m-v/self.d
        assert r>0 and r<1
        w=(1-r)**2
        atom=1-self.d/(1-r)
        regular=self.d*self.root_band/((w+r*self.b)*arb.pi())
        theta=self.b*w/self.d
        return ((theta*(atom+regular-p)+theta**2*(1-p)**2/2-self.tail)/2).max(0)

    def extra_row(self, v, p, h):
        root_p=p.sqrt()
        slope=root_p*h/v
        residual=(1-p*(1+h*h/v)).max(0)
        mean=root_p*(1-h*self.m/v)+slope*self.t/self.root_a
        var=residual+slope*slope/self.a
        cf=((-self.k**2*var/2).exp()*acb(0,self.k*mean).exp()*
            cdf(acb(self.t,self.k*slope/self.root_a))/self.z).real
        return (self.cut-cf).max(0)**2/2

    def value(self, v, p, h):
        return self.variance(v)+self.extra_spectral(v,p)+self.extra_row(v,p,h)


def cover(row):
    s=Loss(row)
    target=arb(row["decrement"])
    v0,v1=map(Fraction,(row["vlo"],row["vhi"]))
    assert rat(v0)>s.d and rat(v1)<2*s.d and rat(v0)<s.vstar<rat(v1)
    assert s.variance(rat(v0))>target and s.variance(rat(v1))>target
    b_exp=common_bad_exponent(row,s.cut)
    assert b_exp<0 and common_bad_exponent(row,(-s.k*s.k/2).exp())>0
    # On the capped variance branch check against the independently enclosed scalar value.
    with (EBASE/"spectral"/"bounds.csv").open() as tab:
        ref=next(r for r in csv.DictReader(tab) if Fraction(r["energy"])==Fraction(row["energy"]))
    f1=(arb(2).log()-arb(".5"))/2
    assert arb(ref["functional_lo"])>arb(ref["annealed_hi"])-f1+target
    witness=s.value(arb(row["v_witness"]),arb(row["p_witness"]),s.d)
    assert target<witness<arb(row["wrong_cap"])
    h=s.d.union(s.d-s.b)
    h_slices=[(s.d-s.b*i/8).union(s.d-s.b*(i+1)/8) for i in range(8)]
    stack=[(v0,v1,Fraction(0),Fraction(1))]
    nodes=leaves=0
    volume=Fraction(0)
    while stack:
        vl,vh,pl,ph=stack.pop()
        nodes+=1
        assert nodes<2000000
        v,p=ball(vl,vh),ball(pl,ph)
        impossible=p*(1+h*h/v)>1
        gain=s.variance(v)+s.extra_spectral(v,p)
        if not impossible and not gain>target and p>0:
            row_gain=s.extra_row(v,p,h)
            if not gain+row_gain>target and row["energy"]==".72" and ph-pl<Fraction(1,1000):
                improved=min(s.extra_row(v,p,cell).lower() for cell in h_slices)
                row_gain=row_gain.max(improved)
            gain+=row_gain
        if impossible or gain>target:
            leaves+=1
            volume+=(vh-vl)*(ph-pl)
            continue
        if (vh-vl)*2 >= (ph-pl):
            mid=(vl+vh)/2
            stack.extend([(vl,mid,pl,ph),(mid,vh,pl,ph)])
        else:
            mid=(pl+ph)/2
            stack.extend([(vl,vh,pl,mid),(vl,vh,mid,ph)])
        assert max(vh-vl,ph-pl)>Fraction(1,10**14),(row["energy"],vl,vh,pl,ph,gain)
    assert nodes==2*leaves-1 and volume==v1-v0
    expected={".675":40171,".68":14170,".69":7023,".70":3595,".72":2686}
    assert expected[row["energy"]]==leaves
    print(row["energy"], "decrement",row["decrement"],"leaves",leaves,"nodes",nodes,"area",volume,
          "upper",arb(ref["functional_hi"])-target,"net",b_exp,"mutant",row["wrong_cap"],"actual",witness,flush=True)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    with (HERE/"parameters.csv").open() as stream:
        inputs=list(csv.DictReader(stream))
    assert len(inputs)==5 and len({x["energy"] for x in inputs})==5
    for row in inputs:
        if len(sys.argv)==1 or row["energy"] in sys.argv[1:]:
            cover(row)
