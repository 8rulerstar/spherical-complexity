"""Direct semicircle quadrature and variational checks; independent of upper_cert."""
import csv
from pathlib import Path
import mpmath as mp
mp.mp.dps=55
mv=mp.mpf
sqrt=mp.sqrt;log=mp.log
g=sqrt(mv('.35'));b=mv('.3');B=mv('10.4');A=mv('3.2');s=mv(9)/16;beta=mv(7)/9
def amplitude(a):
    d=2-a;u=beta*d
    return (1-d/(1-u),(1-u)**2/d)
def objective(E,a):
    d=2-a;k=beta*d
    v=2*d-d*d/s
    entropy=log(d)/2-(1+k*k)/4
    shift=6*E-4*g*a
    om=log(B)/2-mv('.5')+shift**2/(4*B)
    assert 0<shift<2*sqrt(B)
    return (1-log(6*b))/2+om-(E-g*a)**2/(2*b)-beta*v/2+entropy

def check(row):
    e,r,m,t=[mv(row[name]) for name in ['E','radius','anchor','multiplier']]
    ar=mp.findroot(lambda z:mp.diff(lambda a:objective(e,a),z),mv('1.50'),solver='newton')
    E_R=e+g*(ar-r-4);al,q=amplitude(ar-r);_,qs=amplitude(ar+r)
    ws=list(map(mv,row['weights'].split()));ls=list(map(mv,row['widths'].split()))
    assert abs(sum(ws)-1)<mv('1e-45')
    D=6*t*E_R*m*m
    quad=mv(0);cand=mv(0);linear=mv(0);rem=mv(0);mag=mv(0)
    for i,L in enumerate(ls):
        c=D*sum(ws[:i+1]);end=(ls+[mv(4)])[i+1]
        def transformed(angle):
            y=4*mp.sin(angle)**2
            return 16/mp.pi*mp.sin(angle)**2*mp.cos(angle)**2*mp.log1p(-c/(y*(q+beta*y)))
        quad+=mp.quad(transformed,[mp.asin(sqrt(L)/2),mp.asin(sqrt(end)/2)])
        sigma=mp.quad(lambda z: mp.sqrt(4-z*z)/(mp.pi*(qs+beta*L)),[0,sqrt(L)])
        # Upper certificate employs an explicitly smaller square-root lower bound.
        linear+=ws[i]*sqrt(4-L)*sqrt(L)/(mp.pi*(qs+beta*L))
        assert sigma>=sqrt(4-L)*sqrt(L)/(mp.pi*(qs+beta*L))
        mag+=ws[i]*mv('1.958666')*sqrt(2*b/(3*mp.pi))*L**mv('.75')
        rem+=c*c/(mp.pi*q*q)*(1/sqrt(L)-1/sqrt(end))
        rem+=2*c**3/(9*mp.pi*q**3*(1-c/(q*L)))*(L**(-mv(3)/2)-end**(-mv(3)/2))
    cand=(D+quad)/2-t*(2*E_R*m**3+mag)-b*t*t/2
    explicit=t*(3*E_R*m*m*(al+linear)-2*E_R*m**3-mag)-b*t*t/2-rem/2
    curvature=-mp.diff(lambda a:objective(e,a),ar,2)
    outside=min(objective(e,ar)-objective(e,ar+sign*r) for sign in (-1,1))
    target=mv(row['decrement']);reject=mv(row['reject'])
    assert curvature>1 and min(cand,explicit,outside)>target
    direct=objective(e,ar)
    assert min(explicit,outside)<reject
    print(f"E={row['E']} k={row['k']}  U={mp.nstr(direct,24)}  integrated angular/field lower={mp.nstr(cand,16)}  proved minorant={mp.nstr(explicit,16)}  exterior={mp.nstr(outside,16)}")
    # Compare the lower and upper concentrations near the maximizer of (3).
    _,qstar=amplitude(ar);alpha,_=amplitude(ar)
    c0=mv('1.958666')*sqrt(2*b/(3*mp.pi));Rstar=e+g*(ar-4)
    def witness(z):
        mass=alpha+2*z*z/(mp.pi*qstar)
        return (Rstar*mass**3-c0*z**3)**2/(2*b)
    zp=mp.findroot(lambda z:mp.diff(witness,z),{'1.60':.00386,'1.63':.0123,'1.66':.025}[row['E']])
    val=witness(zp)
    lower={'1.60':'3.0063e-8','1.63':'9.4659e-7','1.66':'8.1652e-6'}
    assert val>mv(lower[row['E']]) and 0<zp<1
    print('  stronger ceiling on the scalar surrogate rejected at ell=',mp.nstr(zp**4,15),'surrogate value=',mp.nstr(val,15))
if __name__=='__main__':
    with Path(__file__).with_name('upper_inputs.csv').open() as f:
        for row in csv.DictReader(f): check(row)

def check_joint(e_string,factor):
    import numpy as np
    from scipy.integrate import quad
    E=mv(e_string); ar=mp.findroot(lambda z:mp.diff(lambda a:objective(E,a),z),mv('1.50'))
    alpha,q0=map(float,amplitude(ar));G=float(g);b0=float(b);R=float(E+g*(ar-4))
    q0=float(q0);ac=float(ar)
    # Coordinates z0, band-minus-atom, exterior. Euler jets in a physical
    # ambient frame supply a second computation of the regression.
    for t in [1e-5,.002,.12,1.1]:
        f=lambda z: np.sqrt(4-z*z)/(np.pi*(q0+(7/9)*z*z))
        integ=lambda fun: quad(fun,0,t,epsabs=1e-17)[0]
        m=alpha+integ(f);j=integ(lambda z:z*z*f(z))
        rank=integ(lambda z:z*z*np.sqrt(4-z*z)/np.pi)
        u=np.sqrt(np.array([alpha,m-alpha,1-m]));w=u*np.array([1,1,0])/np.sqrt(m);w0=np.array([1.,0.,0.])
        B0=6*b0*(np.eye(3)+5*np.outer(u,u))
        def joint(v):return 6*b0*(v@u)**5*v
        k0=joint(w0);k=joint(w)
        cov=b0*(w@w0)**6-k@np.linalg.solve(B0,k0);var=b0-k0@np.linalg.solve(B0,k0)
        vals=np.array([2.,2.-j/(m-alpha),(ac-2*m+j)/(1-m)])
        target=6*(float(E)-G*ac)*u-2*G*(vals-ac)*u
        mu=k@np.linalg.solve(B0,target);mu0=k0@np.linalg.solve(B0,target)
        assert abs(mu-(R*m**3+2*G*j*m*m))<2e-14
        assert abs(mu0-R*alpha**3)<2e-15
        assert mu-factor*mu0*cov/var<1.9586659989*np.sqrt(b0*rank)
    print(e_string,'joint-scalar Cameron-Martin test independently checked at four widths.')
if __name__=='__main__':
    for e,kappa in [('1.60',1.00166),('1.63',1.00975),('1.66',1.0281)]: check_joint(e,kappa)
