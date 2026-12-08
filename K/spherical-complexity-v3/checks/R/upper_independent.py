"""Independent verification of the mark-cell scalar loss using interval mpmath."""
import csv
from fractions import Fraction
from pathlib import Path
import mpmath as mp
iv=mp.iv
iv.dps=55; mp.mp.dps=52
def f(x): return iv.mpf(str(x))
def frac(x):return iv.mpf(x.numerator)/x.denominator
pi=iv.pi; beta=f(7)/9; b=f('.3');g=iv.sqrt(f('.35')); s=f(9)/16
c=f('.5')+f('.35')/b-f('5.6')/f('20.8')
rows=Path(__file__).with_name('upper_trials.csv')
def verify(row,claim,wrong):
    e=f(row['E']);m=f(row['anchor']);X=[f(xx) for xx in row['widths'].split()];T=[f(tt) for tt in row['multipliers'].split()];t=sum(T)
    def deriv(a):
        # Differentiate the original directional objective (the determinant bulk branch).
        d=2-a;k=beta*d
        return -4*g*(6*e-4*g*a)/f('20.8')+g*(e-g*a)/b+beta*(1-d/s)-1/(2*d)+beta*k/2
    alo,ahi=Fraction('1.45'),Fraction('1.54')
    for _ in range(97):
        mid=(alo+ahi)/2
        if deriv(frac(mid))>0:alo=mid
        else:
            assert deriv(frac(mid))<0
            ahi=mid
    ar=iv.mpf([frac(alo).a,frac(ahi).b])
    W=[sum(T[:i+1]) for i in range(len(T))]
    tau=sum(ti*f('1.958666')*iv.sqrt(2*b/(3*pi))*xi**(f(3)/4) for ti,xi in zip(T,X))
    arr=[]
    for j in range(2,14):
        p=f(j)-f('1.5')
        arr.append([wi**j*(xi**(-p)-yi**(-p))/(pi*j*p) for wi,xi,yi in zip(W,X,X[1:]+[f(4)])])
    coeff=[sum(z) for z in arr[:-1]]
    def lower(left,right):
        d0=2-ar-frac(left);d1=2-ar-frac(right)
        alpha=1-d0/(1-beta*d0)
        q=(1-beta*d0)**2/d0; Q=(1-beta*d1)**2/d1
        R=e+g*(ar+frac(left)-4); A=6*R*m*m/q
        rem=sum(v*A**j for j,v in enumerate(coeff,start=2))
        rem+=A**13*sum(v/(1-A*w/x) for v,w,x in zip(arr[-1],W,X))
        psi=sum(ti*iv.sqrt(x*(4-x))/(pi*(Q+beta*x)) for ti,x in zip(T,X))
        dist=frac(max(Fraction(0),left,-right))
        return c*dist**2/2+t*(3*R*m*m*alpha-2*R*m**3)+3*R*m*m*psi-tau-b*t*t/2-rem/2
    goal=f(claim); stack=[(Fraction(-1,250),Fraction(0)),(Fraction(0),Fraction(1,250))];cells=0;maxdepth=0
    assert c*f('.004')**2/2>goal
    while stack:
        l,r=stack.pop()
        if lower(l,r)>goal:
            cells+=1;continue
        assert r-l>Fraction(1,2**35), (l,r)
        mid=(l+r)/2;stack.extend([(l,mid),(mid,r)])
    # The upper limit on what this particular scalar minorant proves is tested numerically
    # with the original, unrounded mark optimizer included, not by a diagnostic string.
    center=lower(Fraction(0),Fraction(0));assert center<f(wrong)
    print('E',row['E'],'adaptive cells',cells,'bound',claim,'stronger bound rejected at center',wrong)
def check_two_block_regression():
    # Five independent scalar evaluations on nested subspaces, a separate top
    # probe, and heterogeneous fixed Rayleigh coordinates in both bulk blocks.
    import numpy as np
    p=6; b=.3; g=np.sqrt(.35)
    x=np.array([2.,2.-1e-7,2.-1e-6,2.-1e-4,2.-3e-4,2.-.001,-1.74,-1.60,-.24,-.09,.8])
    u=np.sqrt(np.array([.11,.023,.032,.031,.034,.038,.092,.108,.101,.139,.292])); u/=np.linalg.norm(u)
    z=np.eye(len(u))[0]; r=u@z; mark=(u*u)@x
    probes=[u*(np.arange(len(u))<=i) for i in range(1,6)]
    probes=[v/np.linalg.norm(v) for v in probes]
    theta=np.array([.0003,.0007,.0001,.0006,.0004])
    I=np.array([6,7,8,9]); d=p*b
    A=d*(np.eye(len(u))+(p-1)*np.outer(u,u))
    cross=d*(r**(p-1)*np.eye(len(u))+(p-1)*r**(p-2)*np.outer(u,z))
    root_to_values=np.column_stack([d*(u@v)**(p-1)*v for v in probes])
    raw_to_values=np.column_stack([d*(z@v)**(p-1)*v for v in probes])
    target=p*(1.63-g*mark)*u-2*g*(x-mark)*u
    corrected_cov=raw_to_values-cross@np.linalg.solve(A,root_to_values)
    post=cross@np.linalg.solve(A,target)-corrected_cov@theta
    values=post[I]/(r**5*u[I])+2*g*x[I]
    assert np.ptp(values)<8e-15
    # Alter (C - 2g x) to (C - 1.99g x) in exactly the same four-coordinate test.
    assert np.ptp(post[I]/(r**5*u[I])+1.99*g*x[I])>1e-3
    conditional=d*(np.eye(len(u))+(p-1)*np.outer(z,z))-cross@np.linalg.solve(A,cross.T)
    proj=np.eye(len(I))-np.outer(u[I],u[I])/(u[I]@u[I])
    block=conditional[np.ix_(I,I)]
    assert np.linalg.norm(proj@block@proj-d*(1-r**10)*proj)<9e-15
    print('Five tilted scalar probes: bulk-gradient drift and transverse covariance matched; modified coefficient failed.')
if __name__=='__main__':
    vals=[('1.86750e-8','1.869e-8'),('4.70364e-7','4.72e-7'),('3.42253e-6','3.45e-6')]
    with rows.open() as f0:data=list(csv.DictReader(f0))
    assert len(data)==len(vals)==3
    for row,v in zip(data,vals):verify(row,*v)
    check_two_block_regression()
