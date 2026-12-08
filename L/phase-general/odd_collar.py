"""Exact compact-overlap sign tests in q for odd degrees, including the antipodal limit."""
import csv
from fractions import Fraction as F
from pathlib import Path
from collar import add,mul,positivity,point_value
from obstruction import cubic,schur,iv


def divide_by_1plusq(poly):
    ret=[poly[0]]
    for a in poly[1:-1]:
        ret.append(a-ret[-1])
    assert ret[-1]==poly[-1]
    return ret


def numerator(p,A,B):
    # Return -12B²(1+q²) [(1+q^p)/(1+q)] (1+q)^3 C.
    # All three factors outside (1+q)^3 are strictly positive on [-1,1].
    assert p>=5 and p%2==1
    x=[0,0,1]; h=[0]*(p-4)+[1]; s=[1,1]
    j=add([1],x); d=add([1],mul(x,x,h)); t=mul(x,h)
    S=[int(k%2==0) for k in range(2*(p-4)+1)]
    r=[1]*(p-2)
    w=add(mul([2],r),mul([-1],h,s))
    n=add(mul([-12*B*B],j,d,r,r,s,add(t,[-3])),
          mul([16*B*B],j,d,x,r,r,r),
          mul([-12*B*B],d,add([1],mul(j,S)),s,s,s),
          mul([-3*B*B],d,x,w,w,add(mul([4],s),mul(j,r))),
          mul([-3*p],h,j,s,*[add(mul([2*A],s),mul([B],x,w))]*2))
    return divide_by_1plusq(n)


def directed(p,typ):
    a= -F((p-1)*(p-4),2*p) if typ=='total' else -F((p-1)*(p-5),4*p)
    poly=numerator(p,a.numerator,a.denominator)
    for q in [F(-3,4),F(1,2)]:
        multiplier=-12*a.denominator**2*(1+q*q)*(1+q**p)*(1+q)**2
        assert point_value(poly,q)==multiplier*cubic(p,q,a)
    # Check the two unit intervals separately: y=q or y=-q.
    counts=[positivity(poly),positivity([v*(-1)**i for i,v in enumerate(poly)])]
    return p,typ,str(a),*counts


def main():
    rows=[]
    for p in range(5,100,2):
        for mode in ['maxima','total']:
            if mode=='total' and p>11:
                continue
            data=directed(p,mode)
            assert min(data[-2:])>0,data
            rows.append(data)
    assert len(rows)==52
    with Path(__file__).with_name('odd-bernstein.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['p','onset','alpha','positive_overlap_certified_intervals','negative_overlap_certified_intervals'])
        w.writerows(rows)
    for p in [5,11,99]:
        for w in [F(1,10),F(1),F(4)]:
            t=F(1,2**38)
            limit=iv(w-w*w)-(1+2*iv(w)).log()/2
            for mode in ['total','maxima']:
                value=schur(p,iv(-1+t),iv(w*t),mode)
                assert limit.negative() and value.negative()
                error=value-limit
                assert max(-error.lo,error.hi) < iv('0.000001').lo
    print('18 unscaled Schur tests recover the antipodal joint limit.')
    print('52 odd-degree onsets certified on both entire normalized half intervals.')


if __name__=='__main__':
    assert __debug__
    main()
