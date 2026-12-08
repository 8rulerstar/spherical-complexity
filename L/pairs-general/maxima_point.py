"""Maximum-count interval at p=12, u=1/250 in the original energy units."""
from fractions import Fraction as F
from time import perf_counter
from obstruction import Poly,I,UNIT,log_pos
from low_degree import unit_bernstein,split

p=12; u=F(1,250); c=F(1500,1501)
y=(2+u)/(2*(1+u)); V=1+(p-1)*u; A=1+u

def upper(z):
    x=Poly(0,1); t=Poly(0,0,0,0,0,1); R=Poly(1,1,1,1,1)
    den=(1+x)*(1+x*t)
    w=2*(1+x*t); C=p*u*t*(1+x); B=u*R*den
    S=w+B+C
    A2=w*B*(y*y)+w*C*(y-z/u)**2+C*B*(z/u)**2
    A2den=S*den
    loss=x*u*R*(2+u+u*t)
    s=2*(1+u)**2+loss
    A3=loss*(3*s*s+loss*loss)
    A3den=3*s*s*s
    num=x*A2*A3den-A2den*A3
    assert num[0]==num[1]==0
    return Poly(*num[2:]),A2den*A3den

def test(z,floor):
    num,den=upper(z)
    value=num+floor*den
    stack=[(F(0),F(1),unit_bernstein(value))]
    count=0
    while stack:
        a,b,coeff=stack.pop()
        if max(coeff)<0:
            count+=1;continue
        if coeff[0]>0 or coeff[-1]>0: return False,a if coeff[0]>0 else b
        assert b-a>F(1,2**30)
        m=(a+b)/2;l,r=split(coeff)
        stack.extend([(a,m,l),(m,b,r)])
    return True,count

def actual_residual(z,q):
    x=q*q;t=q**(p-2);b=u*(1-t)/(1-x);h=p*u*t/(1+x*t);w=2/(1+x)
    f=(w*b*y*y+w*h*(y-z/u)**2+h*b*(z/u)**2)/(w+b+h)
    angular=1+x*b*(2+u+u*t)/(1+u)**2
    return x*f-log_pos(I(angular))/2

def one(z):
    t=(2*y+p*z)/I(V).sqrt()
    h=2/(t+(t.sq()-4).sqrt())
    return (1+log_pos(I(V/A)))/2+h.sq()/2+log_pos(1/h)-y*y-p*z*z/(2*u)

if __name__=='__main__':
    assert __debug__
    start=perf_counter()
    lo,hi=F('.0039592'), F('.003962')
    z0=(2*I(V).sqrt()-2*y)/p
    assert I(lo).hi<z0.lo<z0.hi<I(hi).lo
    for z in [lo,hi]:
        ok,n=test(z,F('1e-9'))
        assert ok
        ok,q2=test(z,F('.01'))
        assert not ok
        q=F(3,4)
        false=actual_residual(z,q)+F('.01')*q**4
        assert false.lo>0
        print("z",z,"valid overlap cells",n,"changed .01 rejected at x",q2)
    rate=one(hi); energy_hi=(y+hi)*I(2*c).sqrt()
    onset=(y+z0)*I(2*c).sqrt()
    assert I(hi/u).lo>(1/I(V).sqrt()).hi
    assert z0.lo>(u/I(V).sqrt()).hi
    print("original energy",float(F(onset.lo,UNIT)),float(F(energy_hi.hi,UNIT)), "uniform point lower",float(F(rate.lo,UNIT)))
    assert I('1.41652742087922').hi<energy_hi.lo and I('1.41652742087923').lo>energy_hi.hi
    assert rate.lo>I('0.00000039562').hi
    print("Elapsed",perf_counter()-start)
