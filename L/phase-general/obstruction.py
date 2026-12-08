"""Integer-degree obstruction, direct Schur checks and quantitative large-degree sign."""
import csv
from fractions import Fraction as F
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'phase'))
from intervals import iv, decimal_bounds


def cubic(p,q,alpha):
    x=q*q
    h=q**(p-4)
    R=(1-x*h)/(1-x)
    S=(1-x*h*h)/(1-x)
    U=R-h/2
    return (R*R*(x*h-3)-4*x*R**3/3+1/(1+x)+S+
            x*U**2*(4/(1+x)+R)+p*h*(alpha+x*U)**2/(1+x*x*h))


def schur(p,q,u,mode):
    # Unreduced two-component symmetric covariance, including the planar derivative.
    x=q*q
    c=(iv(1)/2,u/p)
    j=(2+u)/(2*(1+u))
    if mode=='total':
        z=2*j*u*(1+2*(p-1)*u/p)/(2+p*u)
    else:
        z=2*((1+(p-1)*u).sqrt()-j)/p
    a=1+u
    aq=q+u*q**(p-1)
    bq=1+(p-1)*u*q**(p-2)
    d1=c[0]*(1+x)
    d2=c[1]*(1+q**p)
    v1=q
    v2=u*q**(p-1)
    planar=a+(1-x)*bq-q*aq
    s11=d1-(1-x)*v1*v1/planar
    s22=d2-(1-x)*v2*v2/planar
    s12=-(1-x)*v1*v2/planar
    det=s11*s22-s12*s12
    assert det.positive()
    cost=(s22*j*j-2*s12*j*z+s11*z*z)/det
    return ((1-x)/(1-(aq/a)**2)).log()/2+j*j/c[0]+z*z/c[1]-cost


def large_degree():
    a=F(19,40)  # .475
    r=F(2,9)
    # e²<8 and exp(48/25)>6. Bound e by summing to order 4 and a geometric tail.
    from math import factorial
    e_upper=sum(F(1,factorial(n)) for n in range(5))+F(1,factorial(5))*F(6,5)
    exp_lower=sum(F(48,25)**n/factorial(n) for n in range(6))
    assert e_upper**2<8 and exp_lower>6
    assert (1-F(2,100))**2>F(24,25)
    assert (1-F(24,25)/8)/(4-F(4,100))==r
    assert (1-F(1,100))*(1-F(4,100))/2>a
    margin=F(1,8)/F(7,6)*(a-r)**2-r**3/3-F(19,6)*r**2/100
    assert margin>F(15,10000)
    return margin


def main():
    rows=[]
    small=F(1,2**19)
    for p in range(12,100):
        alpha=-F((p-1)*(p-4),2*p)
        # Coarse grid locates a witness. Then certify its sign exactly.
        def fast(q):
            return cubic(p,q,float(alpha))
        cand=max(range(1,100),key=lambda i:fast(i/100))
        q=F(cand,100)
        val=cubic(p,q,alpha)
        assert val>0
        direct=schur(p,iv(q),iv(small),'total')
        assert direct.positive()
        rows.append((p,str(q),str(val),*decimal_bounds(direct,34)))
    with Path(__file__).with_name('obstruction.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['p','q','exact_cubic_coefficient','direct_pair_lower','direct_pair_upper'])
        w.writerows(rows)
    assert len(rows)==88
    margin=large_degree()
    print('p=12..99, 88 exact positive coefficients and 88 separately positive unreduced Schur values at u=2^-19.')
    print('p>=100, coefficient >=',margin,'*p^3 > .0015 p^3.')
    # Compute an independent check of the sign, prefactor and asymptotic normalization for both marks.
    for p in [4,6,10,12,21,64,100]:
        for mode in ['total','maxima']:
            alpha=-F((p-1)*(p-4),2*p) if mode=='total' else -F((p-1)*(p-5),4*p)
            q=F(3,4)
            predicted=cubic(p,q,alpha)
            u=F(1,2**34)
            val=schur(p,iv(q),iv(u),mode)/iv(q**4*u**3)
            error=val-iv(predicted)
            allowance=iv(max(F(1),abs(predicted))/1000000)
            assert error.lo>= -allowance.lo and error.hi<= allowance.lo
            if p==4 and mode=='total':
                assert (val-iv(-predicted)).negative()    # Reversed deficit sign is rejected.
    print('Unreduced Schur ratio agrees with cubic at 14 separate marks, including odd degree.')


if __name__=='__main__':
    assert __debug__
    main()
