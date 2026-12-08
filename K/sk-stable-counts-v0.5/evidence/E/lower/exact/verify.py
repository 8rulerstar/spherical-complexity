"""Outward enclosure for a constrained two-state pressure."""
from pathlib import Path
import csv
import math
import sys

P = Path(__file__).absolute().parent
from flint import arb as A, acb, arb_series as S, ctx

ctx.prec = 105
ctx.cap = 4
sqrt2 = A(2).sqrt()
rt = (2*A.pi()).sqrt()
log2 = A(2).log()


def normal(x):
    return (-x*x/2).exp()/rt


def cdf(x):
    return (1+(x/sqrt2).erf())/2


def entropy(w):
    return -w*w.log()-(1-w)*(1-w).log()


def point_orth(t, r):
    length = ((1-r)/(1+r)).sqrt()
    shift = -t*t/2
    def kernel(x, analytic):
        return (shift*(1+x*x)).exp()/(1+x*x)
    integral = acb.integral(kernel, 0, length, rel_tol=1e-17, abs_tol=1e-17)
    value = cdf(t)-integral.real/A.pi()
    if not value.is_finite() or not value > 0:
        raise ArithmeticError('orthant')
    return value


def orth(t, r, order):
    low = point_orth(t[0].lower(),r[0].lower())
    high = point_orth(t[0].upper(),r[0].upper())
    answer = S([low.union(high)],prec=order)
    if order > 1:
        dt = 2*normal(t)*cdf(t*((1-r)/(1+r)).sqrt())
        dr = (-t*t/(1+r)).exp()/(2*A.pi()*(1-r*r).sqrt())
        answer += (dt*t.derivative()+dr*r.derivative()).integral()
    return answer


def calc_row(a, r, l, g, order):
    u, w = 1+r, 1-r
    vp, vm = u/(1-2*g*u), w/(1-2*g*w)
    sig = ((vp+vm)/2).sqrt()
    rr = (vp-vm)/(vp+vm)
    shift = a/u+l
    m = shift*vp
    t = m/sig
    pr = orth(t,rr,order)
    pt = 2*normal(t)*cdf(t*((1-rr)/(1+rr)).sqrt())/pr
    mean = m+vp*pt/(2*sig)
    J = -a*a/u-((1-2*g*u)*(1-2*g*w)).log()/2+shift*shift*vp+pr.log()
    return -a*a/2+u*J/2+(mean-2*a)**2/2


def params(e, slack, tguess):
    e, slack = A(e), A(slack)
    m = 2*e
    v = 2-m-slack
    M = m*m+v
    def residue(t):
        s = normal(t)/cdf(t)
        return (1-s*(t+s))/(t+s)**2-v/(m*m)
    lo, hi = A(tguess)-A('1e-11'), A(tguess)+A('1e-11')
    assert residue(lo) > 0 and residue(hi) < 0
    t = lo.union(hi)
    B = (t+normal(t)/cdf(t))/m
    l, g = t*B-e, (1-B**2)/2
    phi = -e*e/2-B.log()+t*t/2+cdf(t).log()
    s = log2-e*e/2+phi-l*m-g*M
    return m,v,M,l,g,s


def upper(q, prm, trial, central, order):
    q = S([q,1] if order>1 else [q],prec=order)
    m,v,M,l,g,s = prm
    e = m/2
    if central:
        a = e*v/(2-v)
        zp,zm = e+a*q,e-a*q
    else:
        zp,zm,l,g = trial
    assert g<=0
    return log2+entropy((1+q)/2)+calc_row(zp,q,l,g,order)+calc_row(zm,-q,l,g,order)-2*l*m-2*g*M-2*s


def altered_pair_control(prm):
    q=A('.001')
    v=prm[1]
    lower=entropy((1+q)/2)-log2-(1-q*q).log()/2-v*q*q/(1-q*q)
    changed=lower+A('.000001')
    assert changed>0
    print('[구간산술 인증] actual pair excess plus .000001 below zero at q=.001 FAIL; lower',changed,flush=True)


def certify(energy, src=P/'dual.csv'):
    rows = [r for r in csv.DictReader(src.open()) if r['e']==energy]
    assert len(rows)==500
    prm = params(energy,rows[0]['slack'],rows[0]['t'])
    altered_pair_control(prm)
    w = prm[-1]
    assert entropy(A('.001')) < w/2
    atzero = 2*upper(A(0),prm,None,True,3)[2]
    analytic = prm[1]*(2-prm[1]+prm[0])*(prm[0]+prm[1]-2)/(2-prm[1])
    assert atzero.overlaps(analytic) and atzero<0
    wrong = A(str(math.floor(float(atzero.mid())*1000)/1000))
    assert atzero > wrong
    print('[구간산술 인증]',energy,'s',w,'curvature',atzero,'control curvature below',wrong,'FAIL',flush=True)
    records = []
    def cover(a,b,i,depth=0):
        lo,hi = A(a)/1000,A(b)/1000
        mid = (lo+hi)/2
        cell = lo.union(hi)
        try:
            if i is None:
                value = 2*upper(cell,prm,None,True,3)[2]
            else:
                trial = tuple(A(rows[i][key]) for key in ('plus','minus','lam','gam'))
                base = upper(mid,prm,trial,False,1)[0]
                deriv = upper(cell,prm,trial,False,2)[1]
                value = base+deriv*(cell-mid)
            passed = value.is_finite() and value<0
        except (ValueError,ArithmeticError,ZeroDivisionError):
            passed = False
        if passed:
            records.append(('center' if i is None else 'middle',a,b,float(value.upper())))
        else:
            if depth >=20:
                raise ValueError(('uncovered',energy,a,b,i))
            cover(a,(a+b)/2,i,depth+1)
            cover((a+b)/2,b,i,depth+1)
    cover(0,40,None)
    for j in range(20,499):
        cover(2*j,2*j+2,j)
    assert records[0][1]==0 and records[-1][2]==998
    assert all(a[2]==b[1] for a,b in zip(records,records[1:]))
    with (P/('boxes-'+energy+'.csv')).open('w') as fp:
        writer=csv.writer(fp)
        writer.writerow(['domain','1000q_low','1000q_high','upper_display'])
        writer.writerows(records)
    for k in ('center','middle'):
        vals=[v for p,lo,hi,v in records if p==k]
        print('[구간산술 인증]',energy,k,'panels',len(vals),'largest upper',max(vals))
    print('[구간산술 인증]',energy,'tail',entropy(A('.001')),'<',w/2)


if __name__=='__main__':
    for e in sys.argv[1:] or ['0.69','0.70','0.72','0.74']:
        certify(e)
