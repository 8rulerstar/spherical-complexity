"""Interval-arithmetic certificates for the two criteria of the paper.

lower_*  : hypotheses (H1)-(H3) of Theorem 1.1 at a rational energy E0.
upper    : hypotheses of Theorem 1.2 at a rational energy E1, i.e. a positive lower bound for Phi(E1).
All inputs are exact rationals. Every comparison uses an outward-rounded interval end point.
Floating point numbers appear only in progress reports.
"""
from fractions import Fraction as Fr
from mpmath import iv


class Undecided(Exception):
    """A denominator or variance could not be bounded away from zero on this interval."""


def I(f):
    f = Fr(f)
    return iv.mpf(f.numerator) / f.denominator


def hull(lo, hi):
    return iv.mpf([I(lo).a, I(hi).b])


def one_point(xi, E):
    """Constants of Section 1 as intervals, with the scalar conditions."""
    c = {k: I(v) for k, v in xi.items()}
    E = I(E)
    x0 = sum(c.values())
    A = sum(k * v for k, v in c.items())
    B = sum(k * (k - 1) * v for k, v in c.items())
    if not (B - A).a > 0:
        raise ValueError("xi must have at least two different degrees")
    beta = E / (x0 + A * A / (B - A))
    delta = beta * A / (B - A)
    y = {k: v * (beta + k * delta) for k, v in c.items()}
    conditions = {
        "bulk": (delta * delta * B).b < 1,                                   # E < E_b
        "Sigma>0": (iv.log(B / A) - beta * E).a > 0,                         # (H1), formula (1.2)
        "E<E_loc": (beta + 2 * delta).b < ((A + 2 * c[2]) / (iv.sqrt(2 * c[2]) * A)).a,   # (H2)
    }
    return dict(c=c, E=E, x0=x0, A=A, B=B, beta=beta, delta=delta, y=y), conditions


# ---------------------------------------------------------------- Theorem 1.1, condition (H3)

def _v_coefficients(k):
    """(1+q^k) times the k-th summand of V(q)/c_k, divided exactly by (1-q); integer coefficients."""
    p = [0] * (2 * k + 1)
    for shift in (0, k):                      # (1+q^k)(1+(k-1)q^(k-2)-(k-1)q^k-q^k)
        p[shift] += 1
        p[shift + k - 2] += k - 1
        p[shift + k] -= k
    p[2 * k - 2] -= k                         # -k q^(2k-2) (1-q^2)
    p[2 * k] += k
    if sum(p) != 0:
        raise ArithmeticError("not divisible by 1-q")
    out, s = [], 0
    for v in p[:-1]:
        s += v
        out.append(k * s)
    return out


_V = {}


def delta_upper(m, q):
    """Upper bound for Delta(q;E) on the interval q (for |q|<=1/20: for Delta(q;E)/q^2)."""
    c, A, y = m["c"], m["A"], m["y"]
    odd = [k for k in c if k % 2]
    if odd and q.a < I("-97/100").a:
        # L <= 0 and -G^2/V <= 0 are dropped; q^k/(1+q^k) is increasing in q for odd k, at most 1/2 for even k
        z = iv.mpf(q.b)
        return sum(y[k] ** 2 * z ** k / (c[k] * (1 + z ** k)) if k % 2 else y[k] ** 2 / (2 * c[k]) for k in c).b
    vs = sum(k * c[k] * q ** (k - 2) for k in c) / A                       # xi'(q)/(A q)
    s = q * vs
    V = iv.mpf(0)                                                         # V(q)/(1-q)
    for k in c:
        if k not in _V:
            _V[k] = _v_coefficients(k)
        V += c[k] * sum((a * q ** i for i, a in enumerate(_V[k]) if a), iv.mpf(0)) / (1 + q ** k)
    if not V.a > 0:
        raise Undecided
    G = sum(k * y[k] * q ** (k - 2) / (1 + q ** k) for k in c)              # G/(q sqrt(1-q^2))
    K = sum(y[k] ** 2 * q ** (k - 2) / (c[k] * (1 + q ** k)) for k in c) - (1 + q) * G * G / V
    if abs(q).b <= I("1/20").a:
        return (K - (1 - vs * vs) / (1 - s * s) / 2).b                       # log(1-x) <= -x
    # (1-q^2)/(1-(xi'/A)^2) with the factor 1-q removed
    ratio = (1 + q) / ((1 + s) * sum(k * c[k] * sum(q ** j for j in range(k - 1)) for k in c) / A)
    return (q * q * K + iv.log(ratio) / 2).b


def lower_pieces(xi):
    """Pieces of [-1,1]; [0,1] is enough when all degrees are even, since Delta is then even."""
    start = -100 if any(k % 2 for k in xi) else 0
    return [(Fr(i, 100), Fr(i + 1, 100)) for i in range(start, 100)]


def lower_piece(xi, E, lo, hi, depth=16):
    """Prove Delta<0 on [lo,hi] by bisection. Returns (proved, number of intervals, last undecided interval)."""
    iv.dps = 18
    m, _ = one_point(xi, E)
    stack, count = [(lo, hi, 0)], 0
    while stack:
        l, h, d = stack.pop()
        count += 1
        try:
            if delta_upper(m, hull(l, h)) < 0:
                continue
        except (Undecided, ZeroDivisionError, ValueError):
            pass
        if d >= depth:
            return False, count, [str(l), str(h)]
        mid = (l + h) / 2
        stack += [(l, mid, d + 1), (mid, h, d + 1)]
    return True, count, None


def scalar_conditions(xi, E):
    iv.dps = 25
    return one_point(xi, E)[1]


# ---------------------------------------------------------------- Theorem 1.2

def upper(xi, E, b, q, t0, cells):
    """Lower bound for Phi(E) from Section 6: trial x0 = 1[t>=t0] and its supporting hyperplane."""
    iv.dps = 25
    m, cond = one_point(xi, E)
    c, A, x0 = m["c"], m["A"], m["x0"]
    b, q, t0 = I(b), I(q), I(t0)
    r = 1 - q * q
    xiq = sum(v * q ** k for k, v in c.items())
    dxi = sum(k * v * q ** (k - 1) for k, v in c.items())
    w = dxi ** 2 * r / A
    zeta = lambda t: sum(v * (q * q + r * t) ** k for k, v in c.items()) - w * t
    P0 = (b * b * (zeta(iv.mpf(1)) - zeta(t0)) + t0 / (1 - t0) + iv.log(1 - t0)) / 2
    C = t0 / (1 - t0) ** 2 - 1 / (1 - t0)
    h0 = -b * b * zeta(t0) + t0 ** 2 / 2 / (1 - t0) ** 2

    def h_minus_h0(u):
        v = []
        if u.a <= t0.b:
            v.append((-b * b * zeta(u) + u * u / 2 / (1 - t0) ** 2 - h0).a)
        if u.b >= t0.a:
            v.append((-b * b * zeta(u) + t0 ** 2 / 2 / (1 - t0) ** 2 + C * (u - t0)
                      - iv.log(1 - u) + iv.log(1 - t0) - h0).a)
        return min(v)

    low = min(h_minus_h0(hull(Fr(i, cells), Fr(i + 1, cells))) for i in range(cells - 1))
    # last cell [1-1/cells, 1): zeta(u) <= xi(1), -log(1-u) >= log(cells)
    end = (-b * b * x0 - abs(C) + iv.log(iv.mpf(cells)) + iv.log(1 - t0) - h0).a
    low = iv.mpf(min(low, end, iv.mpf(0).a))
    excess = iv.log(r) / 2 + b * (m["beta"] * xiq + m["delta"] * q * dxi) + P0 + low / 2 - b * b * x0 / 2
    cond["Phi>0"] = excess.a > 0
    return cond, float(excess.a)
