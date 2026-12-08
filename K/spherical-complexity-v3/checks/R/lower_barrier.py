"""Directed certificate for the universal angular-shell pair obstruction."""
from flint import arb, ctx
ctx.prec = 165
def Z(x):
    return arb(str(x))
g = Z('.35').sqrt()
b = Z('.3')
B = Z('10.4')
h = 4*g
s = Z(9)/16
curv = Z('.5')+g*g/b-h*h/(2*B)
rows = [('1.60','9e-8','0.000013','.080','1.4735194775599','1e-9'),
        ('1.63','1.6e-6','0.00013','.130','1.4962412552142','3.9e-8'),
        ('1.66','1e-5','0.0005','.160','1.5169076047985','1.1e-7')]
def score(E,a):
    t=(a-(2-s))/s
    shift=6*E-h*a
    assert 0<shift and shift<2*B.sqrt()
    return -h*shift/(2*B)-a/2+g*(E-g*a)/b-t*t/(2*s*(1-t))
def absmax(x,y):
    return abs(x).union(abs(y)).upper()
def residual(E,a,A,loss,l,q):
    d=2-a
    dm=2-A
    k=7*d/9
    km=7*dm/9
    alpha=1-d/(1-k)
    c0=(1-k)**2/d
    c1=(1-km)**2/dm
    z=Z('.995')
    lam=l*z*c0
    series=(2*arb(1)/3)*(2*z*z.sqrt()*z.sqrt().atanh()+(-z).log1p()+z)
    prior=l.sqrt()*(4-l).sqrt()/(arb.pi()*(c1+7*l/9))
    m=alpha+prior-2*loss/lam-l*l.sqrt()*series/(arb.pi()*lam)
    assert m>q
    t=(1-q*q).sqrt()
    P=arb(6).sqrt()
    cross=P*q**5*t
    H=5*q**4*t*t-q**6
    e0=(E-g*A)/b.sqrt()
    e1=(E-g*a)/b.sqrt()
    Y0=2*g*(2-A-l)*q/(t*(6*b).sqrt())
    Y1=2*g*(2-a)*q/(t*(6*b).sqrt())
    assert Y0>0 and H>0
    CY=absmax(q**6*e1-cross*Y0,q**6*e0-cross*Y1)**2
    CY+=absmax(cross*e1-H*Y0,cross*e0-H*Y1)**2
    CY+=q**10*4*g*g*(4-a*a)/(6*b)
    op=q**6+2*cross+5*q**4+q**5
    J2=arb(15).sqrt()*q**4
    J12=arb(90).sqrt()*(2*q**3+q**4)/3
    conditional_fraction=1-(J2*J2+J12*J12)/(1-op)
    assert conditional_fraction>Z('.99')
    gain=(E+g*a-4*g)**2*q**6/b
    entropy=-l*l.sqrt()/(3*arb.pi())*(-(q/m)**2).log1p()
    return gain-CY/(1-op)-entropy
def check(E,eps,l,q,anchor,threshold):
    a0=anchor.union(anchor+Z('1e-13'))
    assert score(E,anchor)>0 and score(E,anchor+Z('1e-13'))<0
    radius=(2*eps/curv).sqrt()
    out=[]
    for j in range(-50,50):
        u=arb(j)/50
        v=arb(j+1)/50
        x=a0+radius*u
        y=a0+radius*v
        closest=max(0,j,-j-1)
        loss=eps*(1-(arb(closest)/50)**2)
        out.append(residual(E,x.lower(),y.upper(),loss,l,q))
    lo=min(x.lower() for x in out)
    hi=min(x.upper() for x in out)
    assert lo>threshold
    # Evaluate the identical universal lower estimator with a larger target.
    assert hi<2*threshold
    return lo,hi
if __name__=='__main__':
    for settings in rows:
        E,eps,l,q,anchor,threshold=map(Z,settings)
        lo,hi=check(E,eps,l,q,anchor,threshold)
        print(E.str(4),eps.str(5),q.str(5),'100 boxes, minimum estimator',lo.str(16),hi.str(16),
              'strengthened margin', (2*threshold).str(4), 'rejected')
