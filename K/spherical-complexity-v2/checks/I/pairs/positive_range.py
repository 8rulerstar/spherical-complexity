"""Continue the robust a=23/16 maxima lower beyond the maxima Schur onset."""
from fractions import Fraction as F
from certify import R,G,A,B,XI2,one,rational
from contact import quartic
from maxima_branch import depth

def main():
    a=R(23)/16
    lo,hi=F(1668,1000),F(1670,1000)
    assert one(rational(lo),a)[1]>0>one(rational(hi),a)[1]
    for j in range(93):
        m=(lo+hi)/2
        y=one(rational(m),a)[1]
        if y>0: lo=m
        else:
            assert y<0
            hi=m
    assert (6/XI2.sqrt()-(depth(a)-G*a)/B)<R('-.7')
    print('a=23/16 positive endpoint',rational(lo).union(rational(hi)).str(24))
    # A slightly larger interval covers both algebraic/transcendental endpoints.
    left,right=F('1.64192'),F('1.66854')
    assert rational(left)<depth(a) and rational(right)>rational(hi)
    n=32
    total=0
    for i in range(n):
        lo=left+(right-left)*i/n;hi=left+(right-left)*(i+1)/n
        E=rational(lo).union(rational(hi))
        yes,count,val=quartic(E,a,R('-.002'))
        assert yes
        total+=count
    print('PASS Delta<-.002 q^4, 32 closed energy intervals; overlap leaves',total)
    failed=quartic(R('1.66854'),a,R('-.06'))
    assert not failed[0] and failed[1]>0
    print('FAIL shifted quartic -.06 at squared overlap',failed[1],failed[2].str(17))
if __name__=='__main__':main()
