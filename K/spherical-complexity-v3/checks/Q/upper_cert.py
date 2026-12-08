"""Directed certificates for a coupled angular/field test on 3 or 4 nested bands."""
from csv import DictReader
from fractions import Fraction as F
from pathlib import Path
from flint import arb as A, ctx
ctx.prec=200
def ab(x):
    if isinstance(x,F): return A(x.numerator)/x.denominator
    return A(str(x))
def span(lo,hi): return ab(lo).union(ab(hi))
b=ab('.3');g=ab('.35').sqrt();s=ab(9)/16;B=ab('10.4');h=4*g
curv=ab('.5')+g*g/b-h*h/(2*B)
def alpha_q(a):
    d=2-a;k=ab(7)*d/9
    return 1-d/(1-k),(1-k)**2/d
def score(e,a):
    y=(a-(2-s))/s
    return -h*(6*e-h*a)/(2*B)-a/2+g*(e-g*a)/b-y*y/(2*s*(1-y))
def saddle(e):
    # All three U optimizers are strictly interior to the determinant bulk.
    lo,hi=F('1.45'),F('1.54')
    for i in range(100):
        mid=(lo+hi)/2; t=score(e,ab(mid))
        if t>0: lo=mid
        else: assert t<0;hi=mid
    assert score(e,ab(lo))>0 and score(e,ab(hi))<0
    assert 6*e-h*ab(lo)<2*B.sqrt() and 6*e-h*ab(hi)>0
    return span(lo,hi)

def read():
    with Path(__file__).with_name('upper_inputs.csv').open() as f: return list(DictReader(f))
def calc(row):
    e=ab(row['E']);a=saddle(e);radius=ab(row['radius']);m=ab(row['anchor']);t=ab(row['multiplier'])
    ell=list(map(ab,row['widths'].split()));ws=list(map(F,row['weights'].split()))
    assert len(ws)==int(row['k'])==len(ell) and sum(ws)==1 and all(w>0 for w in ws)
    assert all(ell[j]<ell[j+1] for j in range(len(ell)-1))
    alpha,q0=alpha_q(a-radius);_,q1=alpha_q(a+radius); R=e+g*(a-radius-4)
    assert a-radius>2-s and R>0 and q0>0 and q1>q0 and t>0 and m>0
    total=6*t*R*m*m; tail=ab(0);E_s=ab(0);E_t=ab(0); cw=F(0)
    for w,lo,hi in zip(ws,ell,ell[1:]+[ab(4)]):
        cw+=w;lam=total*ab(cw); r=lam/(q0*lo)
        assert r>0 and r<1
        tail+=lam**2/(A.pi()*q0*q0)*(1/lo.sqrt()-1/hi.sqrt())
        tail+=2*lam**3/(9*A.pi()*q0**3*(1-r))*(1/(lo*lo.sqrt())-1/(hi*hi.sqrt()))
        sigma=(4-lo).sqrt()*lo.sqrt()/(A.pi()*(q1+ab(7)*lo/9))
        tau=ab('1.958666')*(2*b/(3*A.pi())).sqrt()*lo**(ab(3)/4)
        E_s+=ab(w)*sigma; E_t+=ab(w)*tau
    inside=t*(3*R*m*m*(alpha+E_s)-2*R*m**3-E_t)-b*t*t/2-tail/2
    exterior=curv*radius*radius/2
    return inside,exterior
# Scalar relaxations unable to reproduce the table's 1RSB deficit at any k.
def upper_on_possible_scalar_loss(E,end):
    e=ab(E);a=saddle(e);alpha,q0=alpha_q(a); R=e+g*(a-4)
    target=ab(end)
    def assess(left,right):
        t=span(left,right)
        mass=(alpha+2*t*t/(A.pi()*q0)).min(ab(1))
        value=(R*mass**3-ab('1.958666')*(2*b/(3*A.pi())).sqrt()*t**3).max(ab(0))
        return value*value/(2*b)
    # t = ell**(1/4), test all widths up to 4 by extending to t=3/2.
    queue=[(F(0),F(3,2))];cells=0;largest=ab(0)
    while queue:
        left,right=queue.pop();res=assess(left,right)
        if res<target:
            cells+=1;largest=largest.max(res.upper());continue
        assert right-left>F(1,2**42), (left,right,res)
        mid=(left+right)/2;queue.extend([(left,mid),(mid,right)])
    return cells,largest

if __name__=='__main__':
    rows=read(); assert len(rows)==6
    for i in range(0,len(rows),2):
        small,large=rows[i:i+2]
        assert small['E']==large['E'] and int(small['k'])==3 and int(large['k'])==4
        assert set(small['widths'].split()) < set(large['widths'].split())
    for row in rows:
        lo,out=calc(row)
        assert lo>ab(row['decrement']) and out>ab(row['decrement'])
        strengthened=ab(row['reject'])
        assert lo<strengthened or out<strengthened
        print('E',row['E'],'bands',row['k'],'inside',lo.str(19),'exterior',out.str(19),'certified decrement',row['decrement'],'strengthened',row['reject'],'rejected')
    ends=[('1.60','3.007e-8','3.01650e-8'),('1.63','9.475e-7','9.67228e-7'),('1.66','8.188e-6','8.73977e-6')]
    for E,cap,physical in ends:
        n,top=upper_on_possible_scalar_loss(E,cap)
        assert top<ab(cap)<ab(physical)
        print('E',E,'all-width scalar relaxation cannot certify a decrement above',cap,'cells',n,'maximum cell upper',top.str(15))
