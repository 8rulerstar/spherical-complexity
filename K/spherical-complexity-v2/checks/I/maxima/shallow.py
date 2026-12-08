"""Independent direct checks of the analytic shallow interpolation and entropy."""
from pathlib import Path
import sys
import mpmath as mp

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'pairs'))
from independent import independent_rate
from certify import R, excess_over_square

mp.mp.dps=55
F=mp.mpf
c,b=F('.7'),F('.3')
g=mp.sqrt(c/2);h=4*g;A=2*c+6*b;B=2*c+30*b;s=6*b/A
mc=2-s;S=(2*g*B-6*b*h)/(B-b*h**2);Et=mc/S
L0=6*R('.3')*(R('3.2')+R('1.4'))/R('3.2')**2
assert (1+L0).log()/2>R('.29') and not (1+L0).log()/2>R('.31')
print('zero-energy directed lower for -Delta_0/q^2:',((1+L0).log()/2).str(24))
for frac in (F(0),F('.3'),F('.7'),F('.98'),F(1)):
    m=mc*frac;E=Et*frac
    def measure(th):
        v=mp.sin(th)
        den=(mc-m-2*mc*mp.sin(th/2)**2)**2+s*s*v*v
        return (2*s*v*v/(mp.pi*den)) if den else (2/(mp.pi*s))
    def log_int(th):
        v=mp.sin(th)
        den=(mc-m-2*mc*mp.sin(th/2)**2)**2+s*s*v*v
        return v*v*mp.log(s/den)/mp.pi if den else F(0)
    grid=[0,mp.pi/4,mp.pi/2,mp.pi]
    moments=[mp.quad(lambda th:measure(th)*(2*mp.cos(th))**j,grid) for j in range(3)]
    ent=mp.quad(log_int,grid)
    ent_target=mp.log(s)/2-m*m/4-(s-1)/2
    err=max(abs(x-y) for x,y in zip(moments+[ent],[1,m,m*m+s,ent_target]))
    assert err<F('1e-39')
    exerr=F(0)
    for q in map(F,('.001','.2','.75','.999')):
        value=independent_rate(q,E,m)
        expected=(1-frac**2)*independent_rate(q,0,0)+frac**2*independent_rate(q,Et,mc)
        arq=R(str(q));xx=arq**2
        comp=xx*excess_over_square(xx,R(str(E)),R(str(m)))
        exerr=max(exerr,abs(value-expected),abs(value-F(comp.mid().str(38,radius=False))))
        assert value< -F('.049999')*q**4
    print('E/Et',str(frac),'moment/log error',mp.nstr(err,4),'pair interpolation/direct Arb error',mp.nstr(exerr,4))
    assert exerr<F('1e-36')
