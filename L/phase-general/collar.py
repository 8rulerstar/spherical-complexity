"""Exact positivity of the small-u cubic coefficient of -Delta(q)/q^4 at even degrees."""
import csv
from fractions import Fraction as F
from math import comb
from pathlib import Path


def add(*polys):
    return [sum(v[i] for v in polys if len(v)>i) for i in range(max(map(len,polys)))]


def mul(*polys):
    result=[1]
    for poly in polys:
        acc=[0]*(len(result)+len(poly)-1)
        for i,a in enumerate(result):
            if a:
                for j,b in enumerate(poly):
                    if b:
                        acc[i+j]+=a*b
        result=acc
    return result


def numerator(p,alpha):
    assert p>=4 and p%2==0
    x=[0,1]
    i=(p-4)//2
    R=[1]*(i+1)
    R4=[1]*i or [0]
    S=[1]*(p-3)
    h=[0]*i+[1]
    j=add([1],x)
    t=mul(x,h)
    d=add([1],mul(x,t))
    w=add([1],mul(j,R4))
    A,B=alpha.numerator,alpha.denominator
    return add(mul([-12*B*B],j,d,R,R,add(t,[-3])),
               mul([16*B*B],j,d,x,R,R,R),
               mul([-12*B*B],d,add([1],mul(j,S))),
               mul([-3*B*B],d,x,w,w,add([4],mul(j,R))),
               mul([-3*p],h,j,*[add([2*A],mul([B],x,w))]*2))


def to_positive_axis(poly):
    n=len(poly)-1
    return [sum(a*comb(n-j,i-j) for j,a in enumerate(poly[:i+1]) if a) for i in range(n+1)]


def translate_half(poly,index):
    n=len(poly)-1
    # 2^n f((index+x)/2). The compensating factor preserves signs.
    return [sum(poly[i]*comb(i,j)*(1<<(n-i))*(index**(i-j)) for i in range(j,n+1) if poly[i])
            for j in range(n+1)]


def positivity(poly,depth=0):
    if all(a>0 for a in to_positive_axis(poly)):
        return 1
    if poly[0]<=0 or sum(poly)<=0:
        return 0
    assert depth<=15, 'Refine the positivity calculation.'
    pieces=[positivity(translate_half(poly,i),depth+1) for i in range(2)]
    return sum(pieces) if all(pieces) else 0


def point_value(poly,x):
    result=F(0)
    for a in reversed(poly):
        result=result*x+a
    return result


def check(p,mode):
    alpha= -F((p-1)*(p-4),2*p) if mode=='total' else -F((p-1)*(p-5),4*p)
    N=numerator(p,alpha)
    leaves=positivity(N)
    witness=''
    if not leaves:
        candidates=[F(1,2)]+[F(j,100) for j in range(1,100)]
        witness=next(v for v in candidates if point_value(N,v)<0)
    return p,mode,str(alpha),leaves,str(witness),N[0],sum(N)


def main():
    rows=[]
    for p in range(4,102,2):
        for mode in ['total','maxima']:
            data=check(p,mode)
            if mode=='maxima' or p<=10:
                assert data[3]>0 and not data[4], data
            else:
                assert data[3]==0 and data[4], data
            rows.append(data)
    assert len(rows)==98
    with Path(__file__).with_name('bernstein.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['p','onset','alpha','certified_intervals','counterexample_x','numerator_at_0','numerator_at_1'])
        w.writerows(rows)
    assert sum(r[3]>0 for r in rows)==53
    print('53 strict whole-interval certificates, 45 rational counterexamples; maximum interval count',max(r[3] for r in rows))
    false=numerator(4,F(1))
    assert positivity(false)==0 and false[0]<0
    print('Replacing the p=4 total pure-mark coefficient by 1 fails at q=0; numerator',false[0])


if __name__=='__main__':
    assert __debug__
    main()
