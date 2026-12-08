"""Leading weak-mixture sign over the whole overlap axis in degrees 4 through 11."""
from fractions import Fraction as F
from math import comb
import time
from obstruction import Poly


def powers(q,n):
    return Poly(*(0 for _ in range(n)), q**n)


def remove_endpoint(P):
    # Divide by all nonnegative factors x and 1-x that vanish at the endpoints.
    l,m=0,0
    while P and P[0]==0:
        P=Poly(*P[1:]); l+=1
    while sum(P)==0:
        assert len(P)>1
        s=F(0); vals=[]
        for z in P[:-1]:
            s+=z; vals.append(s)
        P=Poly(*vals);m+=1
    return P,l,m


def exact_numerator(p,sign,branch):
    r=F(1,p); x=Poly(0,0,1); t=powers(sign,p-2)
    d=1-x; b=r*(1-t); c=1+x*t; w=(1+x)*F(1,2)
    beta=-(1-2*r)**2/2 if branch=="all" else -(1-4*r+5*r*r)/4
    # Cubic coefficient = x*P/(d^3 c). For |q|<1 all denominators are positive.
    return c*(r*r*b*(t-F(3,4))*d*d+r*b*b*(w+x*(t-3))*d+
              b*b*b*(w*w-F(4,3)*x*x)) + t*(beta*d+b*w)*(beta*d+b*w)*d


def unit_bernstein(P):
    n=len(P)-1
    return tuple(sum(P[i]*F(comb(k,i),comb(n,i)) for i in range(k+1)) for k in range(n+1))


def split(B):
    left=[B[0]];right=[B[-1]]
    while len(B)>1:
        B=tuple((b+c)/2 for b,c in zip(B,B[1:]))
        left.append(B[0]);right.append(B[-1])
    return left,list(reversed(right))


def verify(p,sign,branch):
    P, nl,nr=remove_endpoint(exact_numerator(p,sign,branch))
    cells=[]; stack=[(F(0),F(1),unit_bernstein(P))]
    while stack:
        l,r,B=stack.pop()
        if max(B)<0:
            cells.append((l,r,max(B))); continue
        if B[0]>0 or B[-1]>0:
            raise ArithmeticError(p,sign,branch,l,r)
        assert r-l>F(1,2**25)
        m=(l+r)/2;lo,hi=split(B)
        stack.extend([(l,m,lo),(m,r,hi)])
    cells.sort()
    assert cells[0][0]==0 and cells[-1][1]==1 and all(a[1]==b[0] for a,b in zip(cells,cells[1:]))
    return len(cells),nl,nr

if __name__=='__main__':
    begin=time.perf_counter()
    assert __debug__
    for p in range(4,12):
        for branch in ['all','max']:
            pairs=[(sign,verify(p,sign,branch)) for sign in ((1,-1) if p%2 else (1,))]
            print(p,branch,'(sign,(cells, zero, one multiplicities))',pairs)
    try: verify(12,1,"all")
    except ArithmeticError as e: print("Extending the negativity claim to p=12 rejected:",e)
    else: raise AssertionError
    print('Elapsed',time.perf_counter()-begin)
