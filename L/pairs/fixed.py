"""Real intervals with integer endpoints in units of 2**(-BITS). Standard library only."""
from fractions import Fraction
from math import isqrt

BITS = 120
UNIT = 1 << BITS


def ceiling(n, d):
    return -((-n) // d)


class Interval:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        assert lo <= hi
        self.lo, self.hi = lo, hi

    @classmethod
    def of(cls, a, b=None):
        if isinstance(a, cls):
            assert b is None
            return a
        a = Fraction(a)
        b = a if b is None else Fraction(b)
        return cls((a.numerator * UNIT) // a.denominator,
                   ceiling(b.numerator * UNIT, b.denominator))

    def __add__(self, other):
        y = self.of(other)
        return Interval(self.lo + y.lo, self.hi + y.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-self.of(other))

    def __rsub__(self, other):
        return self.of(other) - self

    def __mul__(self, other):
        y = self.of(other)
        products = (self.lo * y.lo, self.lo * y.hi, self.hi * y.lo, self.hi * y.hi)
        return Interval(min(products) // UNIT, ceiling(max(products), UNIT))

    __rmul__ = __mul__

    def __truediv__(self, other):
        y = self.of(other)
        assert y.lo > 0 or y.hi < 0, "divisor contains zero"
        i = Interval(UNIT**2 // y.hi, ceiling(UNIT**2, y.lo))
        return self * i

    def __rtruediv__(self, other):
        return self.of(other) / self

    def sq(self):
        lower = 0 if self.lo <= 0 <= self.hi else min(self.lo**2, self.hi**2)
        return Interval(lower // UNIT, ceiling(max(self.lo**2,self.hi**2), UNIT))

    def sqrt(self):
        assert self.lo >= 0
        lo = isqrt(self.lo * UNIT)
        hi = isqrt(self.hi * UNIT)
        return Interval(lo, hi + int(hi*hi != self.hi*UNIT))


I = Interval.of


def atanh_ratio(z, start=0, terms=16):
    """Sum z^(2k)/(2k+2*start+1), k>=0, including its positive tail."""
    assert 0 <= z.lo <= z.hi < UNIT
    zz = z.sq()
    # Monotonicity on [0,1) permits bounding the entire tail at the upper endpoint.
    # The prefactor zz**terms is itself interval-evaluated by Horner's scheme.
    tail = 1/((2*(terms+start)+1)*(1-zz))
    result = Interval(0, tail.hi)
    for k in range(terms-1,-1,-1):
        result = I(Fraction(1,2*(k+start)+1)) + zz*result
    return result


def log_pos(y):
    """For y>=1; used only to isolate scalar roots."""
    y = I(y)
    assert y.lo >= UNIT
    t = (y-1)/(y+1)
    return 2*t*atanh_ratio(t,terms=92)
