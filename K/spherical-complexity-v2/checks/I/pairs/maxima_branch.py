"""All positive-rate local maxima up to the Schur onset, including the low-energy end."""
from fractions import Fraction as F
from certify import R,C,B,G,A,XI2,S,rational,excess_over_square
from contact import normalised_derivative,quartic

def depth(a): return (4*G*a+2*XI2.sqrt())/6

def rate(a):
    return 1+(XI2/A).log()/2-a*a/4-(XI2.sqrt()-G*a)**2/(18*B)

def lower_root():
    # Explicit smaller root of the quadratic exponent. This avoids a sign error
    # from using the rounded energy in the endpoint identity Delta(1)=-J.
    b2=R(1)/4+G*G/(18*B)
    b1=2*XI2.sqrt()*G/(18*B)
    b0=1+(XI2/A).log()/2-XI2/(18*B)
    return (b1-(b1*b1+4*b2*b0).sqrt())/(2*b2)

def convex(x):
    h=2*C+6*B*x*x
    P=h+6*B*(1+x)+2*C+30*B*x*x
    d2=C*(1+x);d6=B*(1+x**3)
    k2=2*C;k6=6*B*x*x
    T=P-x*(k2*k2/d2+k6*k6/d6)
    if not T>0: raise ValueError
    return 2*G**2*(1/d2+x*x/(9*d6)-(k2/d2-k6/(3*d6))**2/T)

def covering(fun,lo,hi,bound,orient):
    todo=[(lo,hi)];leaves=[]
    while todo:
        a,b=todo.pop();mid=(a+b)/2
        zone=rational(a).union(rational(b))
        try: y=orient*fun(zone)
        except ValueError: y=None
        if y is not None and y>bound:
            leaves.append((a,b,y.lower()));continue
        z=orient*fun(rational(mid))
        if z<bound: return False,mid,z
        assert b-a>F(1,2**40)
        todo.extend(((a,mid),(mid,b)))
    leaves.sort()
    assert leaves[0][0]==lo and leaves[-1][1]==hi and all(v[1]==w[0] for v,w in zip(leaves,leaves[1:]))
    return True,len(leaves),min(p[2] for p in leaves)

def main():
    low=lower_root();ac=R(23)/16
    assert (2-S-ac).contains(0) and rate(low).contains(0) and rate(ac)>R('.028')
    print('positive annealed edge a-,E-',low.str(24),depth(low).str(24),'Schur onset',depth(ac).str(24))
    q=covering(convex,F(0),F(1),R('.32'),1)
    assert q[0]
    print('uniform convexity in a, lower derivative floor',q[2].str(12),'leaves',q[1])
    shift=covering(convex,F(0),F(1),R('.6'),1)
    assert not shift[0];print('FAIL convexity >.6 at',shift[1],shift[2].str(12))
    # At the left endpoint R(1) vanishes identically. Differentiate in x on
    # the last 1/64 and use the value itself on the rest.
    E=depth(low);cut=F(63,64)
    q=covering(lambda x:normalised_derivative(x,E,low),cut,F(1),R('.10'),1)
    assert q[0];print('left endpoint R prime > .10 near 1;',q[1],'leaves',q[2].str(12))
    z=covering(lambda x:excess_over_square(x,E,low)/(1-x),F(0),cut,R('.04'),-1)
    assert z[0];print('left endpoint R/(1-x)<-.04 elsewhere;',z[1],'leaves',z[2].str(12))
    zfail=covering(lambda x:normalised_derivative(x,E,low),cut,F(1),R('.22'),1)
    assert not zfail[0];print('FAIL >.22 at',zfail[1],zfail[2].str(12))
    z=quartic(depth(ac),ac,R('-.018'))
    assert z[0];print('right endpoint Delta<-.018 q^4;',z[1],'leaves',z[2].str(12))
    flipped=quartic(depth(ac),ac,R('-.2'));assert not flipped[0]
    print('FAIL quartic bound -.2 at',flipped[1],flipped[2].lower().str(15),flipped[2].upper().str(15))
if __name__=='__main__':main()
