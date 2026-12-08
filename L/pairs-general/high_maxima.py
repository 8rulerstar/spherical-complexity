"""Maximum-contact pair, all integer degrees >=100 at sufficiently weak admixture."""
from fractions import Fraction as F
from pathlib import Path
from time import perf_counter
from functools import lru_cache
from obstruction import I,Interval,UNIT,exp_neg
import json

@lru_cache(maxsize=65536)
def exp_at(n):
    assert n>=0
    steps=0; v=Interval(n,n)
    while v.hi>4*UNIT:
        v=v/2;steps+=1
    result=exp_neg(v)
    for _ in range(steps):
        result=result.sq()
    return result

@lru_cache(maxsize=65536)
def expc_at(n):
    if n==0: return I(1)
    return (1-exp_at(n))/Interval(n,n)

def monotone(f,X):
    return Interval(f(X.hi).lo,f(X.lo).hi)

def scaled(k,r):
    t=monotone(exp_at,k*(1-2*r))
    x=monotone(exp_at,2*k*r)
    B=(1-2*r)*monotone(expc_at,k*(1-2*r))/(2*monotone(expc_at,2*k*r))
    w=(1+x)/2
    C=t/(1+x*t)
    beta=-(1-4*r+5*r.sq())/4
    return (r.sq()*B*(t-F(3,4))+r*B.sq()*(w+x*(t-3))
            +B.sq()*B*(w.sq()-4*x.sq()/3)+C*(beta+B*w).sq())

class FalsePoint(Exception): pass

def verify(floor):
    # Exact dyadic-rational rectangular tiling with binary splits.
    todo=[(F(i),F(i+1),F(0),F(1,100)) for i in range(16)]
    cells=[];total=0
    while todo:
        a,b,c,d=todo.pop()
        X=scaled(I(a,b),I(c,d))
        if X.hi<I(floor).lo:
            cells.append((a,b,c,d,X.hi));total+=(b-a)*(d-c)
            continue
        mid=(a+b)/2;r=(c+d)/2
        P=scaled(I(mid),I(r))
        if P.lo>I(floor).hi: raise FalsePoint(mid,r,P.lo)
        assert max(b-a,(d-c)*200)>F(1,2**18),(a,b,c,d,X.hi)
        if b-a>=(d-c)*100:
            todo.extend([(a,mid,c,d),(mid,b,c,d)])
        else:
            todo.extend([(a,b,c,r),(a,b,r,d)])
    assert total==F(16,100)
    return cells

if __name__=='__main__':
    start=perf_counter()
    assert __debug__
    cells=verify(F('-1e-7'))
    try: verify(F('-.001'))
    except FalsePoint as e: print('false floor rejected',e.args[:2])
    else: raise AssertionError
    # Independently verify the partition by slices over all horizontal edges.
    xs=sorted(set([c[0] for c in cells]+[c[1] for c in cells]))
    assert xs[0]==0 and xs[-1]==16
    def covers(rows):
        for l,r in zip(xs,xs[1:]):
            ys=sorted((c,d) for a,b,c,d,h in rows if a<=l and r<=b)
            if not ys or ys[0][0]!=0 or ys[-1][1]!=F(1,100) or any(x[1]!=y[0] for x,y in zip(ys,ys[1:])):
                return False
        return True
    assert covers(cells)
    assert not covers(cells[:len(cells)//2]+cells[len(cells)//2+1:])
    print("closed k,r rectangle, accepted cells",len(cells),"largest H/x upper",float(F(max(c[-1] for c in cells),UNIT)))
    print("tail exponential bound, rational check",(F(8,3)**13>40*16**3))
    assert F(8,3)**13>40*16**3
    print("Elapsed",perf_counter()-start)
    Path(__file__).with_name('high-maxima-ledger.json').write_text(json.dumps([[str(a),str(b),str(c),str(d),h] for a,b,c,d,h in cells])+"\n")
