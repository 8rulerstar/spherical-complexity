"""Uniform sign of the dual residual, including both endpoint limits (Arb)."""
from fractions import Fraction
from flint import arb, ctx

ctx.prec = 224


def real(value):
    rational = Fraction(value)
    return arb(rational.numerator) / rational.denominator


def box(left, right):
    return real(left).union(real(right))


def xi(t):
    return (7*t**2 + 3*t**6)/10


def slope(t):
    return (7*t + 9*t**5)/5


def curvature(t):
    return real("1.4") + 9*t**4


def profile(q):
    height = curvature(q).rsqrt()
    terminal = (1-q)/((real('3.2')-slope(q))*height)
    return terminal, (height-terminal)/(1-q)


def contact(q):
    d, l = profile(q)
    height = d + l*(1-q)
    return 1-xi(q)-(1-q)*slope(q)-((height/d).log()+d/height-1)/l**2


def root_box():
    left, right = Fraction(37,100), Fraction(39,100)
    positive_left = contact(real(left)) > 0
    assert contact(real(left))*contact(real(right)) < 0
    for _ in range(160):
        mid = (left+right)/2
        value = contact(real(mid))
        assert value > 0 or value < 0
        if (value > 0) == positive_left:
            left = mid
        else:
            right = mid
    assert contact(real(left))*contact(real(right)) < 0
    return box(left, right)


def weights(panels):
    table = []
    for j in range(panels):
        a, b = Fraction(j, panels), Fraction(j+1, panels)
        # Integrals of (1-t)^2/2 and of t on each panel.
        left_weight = ((1-a)**3-(1-b)**3)/6
        right_weight = (b*b-a*a)/2
        table.append((box(a,b), real(left_weight), real(right_weight)))
    return table


def signed_residual(q, x, side, target, table):
    d, l = profile(q)
    total = arb(0)
    if side == "left":
        for t, w, _ in table:
            s = q+(x-q)*t
            total += w*(36*s**3-2*l/(d+l*(1-s))**3)
        return total+target*(1-x)**2
    for t, _, w in table:
        s = 1-(1-x)*(1-t)
        total += w*(curvature(s)-1/(d+l*(1-s))**2)
    return total+target*(x-q)**3


def verify(q, target, table):
    partition = []
    def visit(left, right, side):
        x = q+(1-q)*box(left,right)
        value = signed_residual(q,x,side,target,table)
        if value < 0:
            partition.append((left,right,side))
            return
        mid = (left+right)/2
        point = signed_residual(q,q+(1-q)*real(mid),side,target,table)
        if point > 0:
            raise ValueError((mid, point))
        if right-left < Fraction(1,2**18):
            raise ArithmeticError((left,right,value))
        visit(left,mid,side)
        visit(mid,right,side)
    visit(Fraction(0), Fraction(1,2), "left")
    visit(Fraction(1,2), Fraction(1), "right")
    assert partition[0][0] == 0 and partition[-1][1] == 1
    assert all(a[1]==b[0] for a,b in zip(partition,partition[1:]))
    return [sum(s==side for _,_,s in partition) for side in ("left","right")]


if __name__ == "__main__":
    q = root_box()
    d,l = profile(q)
    assert q > real(".37990950262637988") and q < real(".37990950262637989")
    assert d>0 and l>18*q**3/curvature(q)**(real("1.5"))
    assert 9*q**4 < real("1.4")
    table = weights(256)
    leaves = verify(q,real(".4"),table)
    print("q",q.str(37),"dyadic leaves (left, right)",*leaves)
    assert leaves == [7,69]
    try:
        verify(q,real(".65"),table)
    except ValueError as err:
        mid, lower = err.args[0]
        assert 0 < mid < 1 and lower > 0
        print("Changed coefficient .65 rejected at normalized coordinate",mid,
              "rescaled bounds",lower.lower().str(12),lower.upper().str(12))
    else:
        raise AssertionError("The modified inequality was accepted.")
