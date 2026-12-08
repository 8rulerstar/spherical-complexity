"""Interval certificate for cutoff/mark optimization and a bulk-gradient charge."""
import csv
from fractions import Fraction
from pathlib import Path
from flint import arb,ctx
ctx.prec=220
one=arb(1); pi=arb.pi(); beta=arb(7)/9; g=arb('.35').sqrt(); b=arb('.3')
s=arb(9)/16; curv=arb('.5')+g*g/b-(4*g)**2/arb('20.8')
radius=Fraction(1,250); grid=1000
HERE=Path(__file__).resolve().parent
def ball(x):
    if isinstance(x,Fraction):return arb(x.numerator)/x.denominator
    return arb(str(x))
def score(e,a):
    y=(a-2+s)/s
    return -4*g*(6*e-4*g*a)/arb('20.8')-a/2+g*(e-g*a)/b-y*y/(2*s*(1-y))
def saddle(e):
    lo,hi=Fraction('1.45'),Fraction('1.54')
    for _ in range(130):
        x=(lo+hi)/2;t=score(e,ball(x))
        if t>0:lo=x
        else:
            assert t<0
            hi=x
    assert score(e,ball(lo))>0 and score(e,ball(hi))<0
    return ball(lo).union(ball(hi))
def angular(a):
    d=2-a;k=beta*d
    return 1-d/(1-k),(1-k)**2/d
def row_calc(row):
    e=ball(row['E']);a=saddle(e);m=ball(row['anchor'])
    ell=[ball(x) for x in row['widths'].split()]
    theta=[ball(x) for x in row['multipliers'].split()]
    assert len(ell)==len(theta)>=10 and all(x>0 for x in theta)
    assert all(0<x and x<y for x,y in zip(ell,ell[1:]+[one/100]))
    t=sum(theta); assert 0<t and t<one/100
    tau=[ball('1.958666')*(2*b/(3*pi)).sqrt()*x**(arb(3)/4) for x in ell]
    def calc(lo,hi):
        alpha,q0=angular(a+ball(lo));_,q1=angular(a+ball(hi))
        k=beta*(2-a+ball(-hi)).union(2-a+ball(-lo))
        zeta=k+1/k
        assert zeta>ball('2.8') and zeta<ball('3.2')
        assert q0>ball('.64') and q1<ball('.84')
        R=e+g*(a+ball(lo)-4)
        assert R>0
        sumtheta=arb(0); Remainder=arb(0); reduced=arb(0); excessmass=arb(0)
        for i,(w,x,y) in enumerate(zip(theta,ell,ell[1:]+[arb(4)])):
            sumtheta+=w
            lam=6*R*m*m*sumtheta
            ratio=lam/(q0*x)
            assert q0*(1-ratio)>one/100
            shrink=(x/y).sqrt()
            for j in range(2,14):
                integ=x*x.sqrt()*ratio**j*(1-shrink**(2*j-3))/(pi*j*(arb(j)-arb(3)/2))
                Remainder+=integ if j<13 else integ/(1-ratio)
            excessmass+=2*lam/(pi*q0**2*(1-ratio))*(1/x.sqrt()-1/y.sqrt())
            sigma=(4-x).sqrt()*x.sqrt()/(pi*(q1+beta*x))
            reduced+=w*(3*R*m*m*(alpha+sigma)-2*R*m**3-tau[i])
        assert alpha-excessmass>ball('.045')
        assert lam<one/100
        L=reduced-b*t*t/2-Remainder/2
        dist=max(Fraction(0),lo,-hi)
        return curv*ball(dist)**2/2+L
    inside=None
    for i in range(-grid,grid):
        loc=calc(i*radius/grid,(i+1)*radius/grid)
        inside=loc if inside is None else inside.min(loc)
    exterior=curv*ball(radius)**2/2
    assert exterior>inside+arb('1e-54')
    return inside,calc(Fraction(0),Fraction(0))
def gates():
    # x-density >= sqrt(4-1.8^2)/(2 pi), H<=17 on both bulk intervals
    weight=arb('.3')*(4-arb('1.8')**2).sqrt()/(2*pi*17)
    assert weight>arb('.002')
    # If normalized two-bin residuals were <=1e-5, affine slope/intercept bounds follow.
    moment_limit=arb('1e-5')/weight
    slope=2*moment_limit/arb('1.2')
    cstar_err=slope/(4*g)
    intercept=moment_limit+arb('.3')*slope
    contradictory=g*g*arb('.8')**2-cstar_err*(2*g*arb('5.2')+cstar_err)
    assert contradictory>intercept and contradictory>arb('.17')
    loss=arb('1e-54'); eta=arb('1e-30'); h=one/100
    mult=h*eta/2
    assert arb('.045')-2*loss/mult-2*mult/(pi*h*h*eta.sqrt())>arb('.03')
    # H>=.01 y, strengthened bulk bound H>=2*(.64+2 beta)-.01>4.
    assert 2*(arb('.64')+2*beta)-arb('.01')>4
    tv=(arb(24).sqrt()+1)*(2*loss).sqrt()+2*loss
    assert tv*arb(1503)**2/4<arb('1e-18')
    squared_sep=arb('.03')**5*(arb('.00001')-arb('1e-18'))
    tol=arb('1e-14')
    assert squared_sep>arb('2e-13') and (squared_sep-2*tol)/310>arb('5e-16')
    cost=arb('4e-16')**2/(12*b)
    assert cost>loss
    nentr=(2/(3*pi))*eta**(arb(3)/2)*arb('3e22').log()
    assert nentr<arb('1e-42') and tol**2/arb(1000)>10*nentr
    # Mutate the crucial nonzero-constant bound to zeta=2, D=0.
    zeta=arb(2);C=g*(2+zeta);D=arb(0)
    pol0=C*C-8*g*g*zeta+6*b*D;pol1=4*g*g*(2+zeta)-4*g*C
    assert pol0.contains(0) and pol1.contains(0)
    assert not pol0>intercept
if __name__=='__main__':
    with (HERE/'upper_trials.csv').open() as f:rows=list(csv.DictReader(f))
    assert [r['E'] for r in rows]==['1.60','1.63','1.66']
    claims=['1.86750e-8','4.70364e-7','3.42253e-6']
    rejects=['1.869e-8','4.72e-7','3.45e-6']
    for row,claim,reject in zip(rows,claims,rejects):
        cert,at_center=row_calc(row)
        assert cert>arb(claim) and at_center<arb(reject)
        print(row['E'],'bands',len(row['widths'].split()),'min',cert.str(19),'center',at_center.str(19))
    gates()
    print('Uniform residual, two disjoint gradient gates, entropy budget and discriminating double-root control checked.')
