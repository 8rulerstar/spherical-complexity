"""Closed fixed-point intervals. Every endpoint is an integer divided by SCALE."""
from fractions import Fraction
from functools import lru_cache
from math import isqrt

BITS = 208
SCALE = 1 << BITS


def ceildiv(a, b):
    return -((-a) // b)


class I:
    __slots__ = ('lo', 'hi')

    def __init__(self, lo, hi):
        assert isinstance(lo, int) and isinstance(hi, int) and lo <= hi
        self.lo, self.hi = lo, hi

    def __add__(self, other):
        b = iv(other)
        return I(self.lo + b.lo, self.hi + b.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-iv(other))

    def __rsub__(self, other):
        return iv(other) + (-self)

    def __mul__(self, other):
        if isinstance(other, int):
            if other >= 0:
                return I(other*self.lo, other*self.hi)
            return I(other*self.hi, other*self.lo)
        b = iv(other)
        endpoints = (self.lo*b.lo, self.lo*b.hi, self.hi*b.lo, self.hi*b.hi)
        return I(min(endpoints)//SCALE, ceildiv(max(endpoints), SCALE))

    __rmul__ = __mul__

    def __truediv__(self, other):
        if isinstance(other, int) and other > 0:
            return I(self.lo//other, ceildiv(self.hi, other))
        b = iv(other)
        assert b.lo > 0 or b.hi < 0
        return self * I(SCALE*SCALE//b.hi, ceildiv(SCALE*SCALE, b.lo))

    def __rtruediv__(self, other):
        return iv(other) / self

    def __pow__(self, n):
        assert isinstance(n, int) and n >= 0
        if n == 0:
            return iv(1)
        if self.lo < 0 < self.hi and n % 2 == 0:
            return I(0, ceildiv(max(-self.lo,self.hi)**n,SCALE**(n-1)))
        vals = (self.lo**n,self.hi**n)
        d = SCALE**(n-1)
        return I(min(vals)//d,ceildiv(max(vals),d))

    def sqrt(self):
        assert self.lo >= 0
        upper = isqrt(self.hi*SCALE)
        return I(isqrt(self.lo*SCALE), upper + int(upper**2 != self.hi*SCALE))

    def log(self):
        assert self.lo > 0
        return I(log_point(self.lo).lo, log_point(self.hi).hi)

    def positive(self):
        return self.lo > 0

    def negative(self):
        return self.hi < 0

    def __repr__(self):
        return f'[{Fraction(self.lo,SCALE)}, {Fraction(self.hi,SCALE)}]'


def iv(x=0):
    if isinstance(x,I):
        return x
    if isinstance(x,int):
        return I(x*SCALE,x*SCALE)
    assert isinstance(x,(str,Fraction)), 'Use a rational or a decimal string.'
    f = Fraction(x)
    a = f.numerator*SCALE
    return I(a//f.denominator,ceildiv(a,f.denominator))


def interval(a, b):
    return I(iv(a).lo, iv(b).hi)


def unit_log(z):
    # log z = 2 atanh((z-1)/(z+1)); 1 <= z <= 2.
    assert z.lo >= SCALE and z.hi <= 2*SCALE
    t = (z-1)/(z+1)
    t2 = t*t
    # All terms are nonnegative. Enclose the first 72 outward, then
    # dominate all remaining denominators by 145 and sum geometrically.
    power = t
    partial = iv()
    for j in range(72):
        partial += power/(2*j+1)
        power = power*t2
    remainder = power/(145*(1-t2))
    return 2*(partial + I(0,remainder.hi))


LOG2 = unit_log(iv(2))


@lru_cache(maxsize=512)
def log_point(integer):
    assert integer > 0
    e = integer.bit_length()-1-BITS
    if e >= 0:
        z = I(integer//(1 << e),ceildiv(integer,1 << e))
    else:
        z = I(integer << (-e),integer << (-e))
    return unit_log(z) + e*LOG2


def cover(pieces, left, right):
    if not pieces:
        return False
    seq = sorted(pieces)
    return (seq[0][0] == left and seq[-1][1] == right
            and all(a<b for a,b in seq)
            and all(b == c for (_,b),(c,_) in zip(seq,seq[1:])))


def decimal_bounds(ball, places=24):
    """Outward decimal endpoints for human-readable tables."""
    def fmt(i):
        sign = '-' if i<0 else ''
        a,b = divmod(abs(i),10**places)
        return f'{sign}{a}.{b:0{places}d}'
    return fmt(ball.lo*10**places//SCALE),fmt(ceildiv(ball.hi*10**places,SCALE))


def signed_bisect(fun, left, right, steps):
    left,right=Fraction(left),Fraction(right)
    a,b = fun(iv(left)),fun(iv(right))
    assert a.positive() and b.negative() or a.negative() and b.positive()
    for _ in range(steps):
        mid = (left+right)/2
        val = fun(iv(mid))
        assert val.positive() or val.negative(), 'Increase interval precision.'
        if a.positive() == val.positive(): left=mid
        else: right=mid
    assert fun(iv(left)).positive()==a.positive() and fun(iv(right)).negative()==b.negative()
    return left,right
