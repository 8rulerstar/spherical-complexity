"""Directed one-dimensional maximization and threshold checks for spherical 2+p."""
from pathlib import Path
from fractions import Fraction
import csv
from flint import arb as A, ctx

ctx.prec = 220
ROOT = Path(__file__).resolve().parent

def ball(x):
    if isinstance(x, Fraction):
        return A(x.numerator)/x.denominator
    return A(x)

def omega(x):
    if x < 0:
        return omega(-x)
    if x < 2:
        return x*x/4 - A(1)/2, x/2
    if x > 2:
        g = 2/(x+(x*x-4).sqrt())
        return g*g/2-g.log(), g
    # Cap the potential and its derivative continuously at the upper edge.
    delta=(x-2).abs_upper()
    assert delta<A('.01')
    return A(1)/2+A(0,delta), A(1)+A(0,(2*delta).sqrt()+delta)

class Model:
    def __init__(self,p,c):
        self.p=p
        self.c=ball(c)
        self.r=(self.c/2).sqrt()
        self.h=(p-2)*self.r
        self.A=2*self.c+p*(1-self.c)
        self.B=2*self.c+p*(p-1)*(1-self.c)
        self.s=p*(1-self.c)/self.A
        self.edge=2-self.s
        self.origin=(1+(self.B/self.A).log())/2
        assert self.h>0 and self.A < self.B

    def schur(self,a):
        k=(2-a)/self.s
        assert k>0
        if k>1:
            return A(0),A(0)
        if k<1:
            return k-A(3)/4-k*k/4-k.log()/2,(1-k)**2/(2*self.s*k)
        dev=(k-1).abs_upper()
        assert dev<A('.01')
        # Integrate K' between 1 and k.
        return A(0,dev**3),A(0,dev**2/self.s)

    def rate(self,e,a,conditioned):
        x=(self.p*e-self.h*a)/self.B.sqrt()
        potential, score=omega(x)
        cost=(e-self.r*a)**2/(2*(1-self.c))+a*a/4
        slope=self.r*(e-self.r*a)/(1-self.c)-a/2-self.h*score/self.B.sqrt()
        k,ks=self.schur(a) if conditioned else (0,0)
        return self.origin+potential-cost-k,slope-ks,x

    def optimum(self,e,conditioned,maximum=False):
        e=ball(e)
        lo=Fraction(-8)
        hi=Fraction(2)-Fraction(1,4096) if conditioned else Fraction(8)
        diff=lambda a:self.rate(e,ball(a),conditioned)[1]
        assert diff(lo)>0 and diff(hi)<0
        for _ in range(125):
            mid=(lo+hi)/2
            v=diff(mid)
            if v>0:lo=mid
            elif v<0:hi=mid
            else:
                # Bound distance to root by strong curvature.
                _,v,_=self.rate(e,ball(mid),conditioned)
                curv=1/(2*(1-self.c))-self.h**2/(2*self.B)
                radius=v.abs_upper()/curv
                a=ball(mid)+A(0,radius)
                break
        else:
            a=ball(lo).union(ball(hi))
        if maximum:
            cap=(self.p*e-2*self.B.sqrt())/self.h
            a=a.min(cap)
        val,_,x=self.rate(e,a,conditioned)
        return a,val,x

def secant(rootfn,lo,hi,steps=102):
    low,high=Fraction(lo),Fraction(hi)
    signs=(rootfn(ball(low)),rootfn(ball(high)))
    orient=1 if signs[0]<0 and signs[1]>0 else -1
    assert orient*signs[0]<0<orient*signs[1]
    for _ in range(steps):
        mid=(low+high)/2
        val=orient*rootfn(ball(mid))
        if val<0:low=mid
        elif val>0:high=mid
        else:break
    return ball(low).union(ball(high))

def compact(x):
    return x.str(26)

def main():
    m=Model(6,'.7')
    records=[]
    gap_targets={
        ('1.60',False):('5.1402e-5','5.1404e-5'),
        ('1.63',False):('.00024794','.00024796'),
        ('1.6597',False):('.00067140','.00067143'),
        ('1.66',False):('.00067710','.00067712'),
        ('1.6597',True):('9.1218e-5','9.1221e-5'),
        ('1.66',True):('9.6020e-5','9.6022e-5'),
    }
    depths=('1.60','1.63','1.6597','1.66')
    for e in depths:
        for maximum in (False,True):
            a,f,x=m.optimum(e,False,maximum)
            a1,u,x1=m.optimum(e,True,maximum)
            records.append([e,'maximum' if maximum else 'critical', *map(compact,[a,a1,x,x1,f,u,f-u])])
            if not maximum or e not in ('1.60','1.63'):
                gap=f-u
                lower,changed=map(A,gap_targets[(e,maximum)])
                assert gap>lower and f>u>0
                # The very same lower comparison fails at a slightly raised threshold.
                assert not gap>changed and gap<changed
                print('gap threshold check',e,'maximum',maximum, 'PASS',lower.str(9),'FAIL',changed.str(9))
            else:
                cap=(6*A(e)-2*m.B.sqrt())/m.h
                assert cap<m.edge and (a-a1).contains(0)
                assert (f-u).contains(0)
    with (ROOT/'certified-points.csv').open('w') as out:
        writer=csv.writer(out)
        writer.writerow(['depth','class','annealed_a','conditioned_a','annealed_scaled_radial','conditioned_scaled_radial','annealed_exponent','spectral_upper_exponent','decrement'])
        writer.writerows(records)
    for row in records:
        print(*row[:2], *row[-3:])
    hidden=secant(lambda e:m.optimum(e,False)[1]-A('.02074'),'1.6596','1.6597')
    hidden_upper=m.optimum((hidden.lower()+hidden.upper())/2,True)[1]
    print('rounding compatibility',compact(hidden),compact(hidden_upper))
    assert hidden>A('1.65965') and hidden<A('1.65975')
    assert hidden_upper>A('.020065') and hidden_upper<A('.020075')
    for conditioned in (False,True):
        root=secant(lambda e:m.optimum(e,conditioned)[1],'1.68','1.70')
        print('zero', 'conditioned' if conditioned else 'annealed', compact(root))
        assert root>A('1.687') and root<A('1.691')
    for p,c,br in [(3,'.7',('1.48','1.52')),(4,'.7',('1.53','1.60')),(6,'.7',('1.54','1.58')),(6,'.5',('1.73','1.77'))]:
        m=Model(p,c)
        if (p,c)==(6,'.5'):
            # Exact edge equality is proved separately to avoid branch uncertainty.
            et=A('1.75')
            assert m.rate(et,m.edge,False)[1].contains(0)
        else:
            et=secant(lambda e:m.rate(e,m.edge,False)[1],*br)
        val,_,x=m.rate(et,m.edge,False)
        eta=(m.r/(1-m.c)-m.h*p/(2*m.B))/(1/(2*(1-m.c))-m.h*m.h/(2*m.B))
        if x>2:
            d2=(1-x/(x*x-4).sqrt())/2
            eta=(m.r/(1-m.c)-m.h*p*d2/m.B)/(1/(2*(1-m.c))-m.h*m.h*d2/m.B)
        if (p,c)==(6,'.5'):
            eta=p/m.h
        print('onset',p,c,compact(et),'annealed',compact(val),'x',compact(x),'right coefficient',compact((eta/m.s)**3/6))
        if p==3: assert val<0 and x>2
        else: assert val>0
if __name__=='__main__':
    main()
