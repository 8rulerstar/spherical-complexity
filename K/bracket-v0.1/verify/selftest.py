"""Checks of the formulas and of the certifier itself. They compare with direct evaluations, and include
controls that must fail."""
import random
from fractions import Fraction as Fr
import mpmath as mp
from mpmath import iv
import certificates as C

XI = {2: Fr(3, 5), 3: Fr(9, 25), 8: Fr(1, 25)}


def delta_direct(xi, E, q):
    """Formula (1.4), evaluated literally."""
    f = lambda x: mp.mpf(x.numerator) / x.denominator
    c = {k: f(Fr(v)) for k, v in xi.items()}
    E, q = f(Fr(E)), f(q)
    A = sum(k * v for k, v in c.items())
    B = sum(k * (k - 1) * v for k, v in c.items())
    beta = E / (sum(c.values()) + A * A / (B - A))
    delta = A * beta / (B - A)
    y = {k: v * (beta + k * delta) for k, v in c.items()}
    r = 1 - q * q
    G = mp.sqrt(r) * sum(k * y[k] * q ** (k - 1) / (1 + q ** k) for k in c)
    V = sum(c[k] * k * (1 + (k - 1) * q ** (k - 2) * r - q ** k - k * q ** (2 * k - 2) * r / (1 + q ** k)) for k in c)
    dxi = sum(k * v * q ** (k - 1) for k, v in c.items())
    return mp.log(r / (1 - (dxi / A) ** 2)) / 2 + sum(y[k] ** 2 / c[k] * q ** k / (1 + q ** k) for k in c) - G * G / V


def functional(b, zeta, pts):
    """Crisanti-Sommers functional for a step function x given by [(jump point, value after it)]."""
    pts = sorted(pts)
    knots = [mp.mpf(0)] + [p for p, _ in pts] + [mp.mpf(1)]
    vals = [mp.mpf(0)] + [v for _, v in pts]
    tail = [mp.mpf(0)] * len(knots)
    for i in range(len(vals) - 1, -1, -1):
        tail[i] = tail[i + 1] + vals[i] * (knots[i + 1] - knots[i])
    s = sum(b * b * v * (zeta(knots[i + 1]) - zeta(knots[i])) for i, v in enumerate(vals))
    for i, v in enumerate(vals[:-1]):
        s += mp.quad(lambda t: 1 / (tail[i + 1] + v * (knots[i + 1] - t)), [knots[i], knots[i + 1]])
    return (s + mp.log(1 - pts[-1][0])) / 2


def run():
    mp.mp.dps = 30
    iv.dps = 18
    rng = random.Random(1)
    out = []
    # 1. the interval bound dominates formula (1.4) at random points of random intervals
    bad = n = 0
    for xi in (XI, {2: Fr(3, 10), 4: Fr(63, 100), 20: Fr(7, 100)}, {2: Fr(1, 2), 3: Fr(9, 20), 12: Fr(1, 20)}):
        m, _ = C.one_point(xi, "3/2")
        for _ in range(400):
            lo = Fr(rng.randint(-9990, 9980), 10000)
            hi = lo + Fr(1, rng.choice([1000, 5000, 50000]))
            q = lo + (hi - lo) * Fr(rng.randint(1, 99), 100)
            if q == 0:
                continue
            try:
                ub = C.delta_upper(m, C.hull(lo, hi))
            except (C.Undecided, ZeroDivisionError, ValueError):
                continue
            d = delta_direct(xi, "3/2", q)
            small = max(abs(lo), abs(hi)) <= Fr(1, 20)
            if small:
                d /= mp.mpf(q.numerator) ** 2 / q.denominator ** 2
            n += 1
            bad += not d <= mp.mpf(ub.b if hasattr(ub, "b") else ub) + mp.mpf(10) ** -14
    out.append(("interval bound dominates (1.4) at %d random points" % n, bad == 0 and n > 1000))
    # 2. directional derivative h(u)-h(t0) = 2 a(u) against finite differences of the functional
    b, q, t0 = mp.mpf("0.948"), mp.mpf("0.338"), mp.mpf("0.142337")
    A, r = mp.mpf("2.6"), 1 - q * q
    c = {2: mp.mpf("0.6"), 3: mp.mpf("0.36"), 8: mp.mpf("0.04")}
    w = sum(k * v * q ** (k - 1) for k, v in c.items()) ** 2 * r / A
    zeta = lambda t: sum(v * (q * q + r * t) ** k for k, v in c.items()) - w * t

    def h(u):
        if u <= t0:
            return -b * b * zeta(u) + u * u / (2 * (1 - t0) ** 2)
        return (-b * b * zeta(u) + t0 ** 2 / (2 * (1 - t0) ** 2)
                + (t0 / (1 - t0) ** 2 - 1 / (1 - t0)) * (u - t0) - mp.log((1 - u) / (1 - t0)))
    base = functional(b, zeta, [(t0, mp.mpf(1))])
    closed = (b * b * (zeta(1) - zeta(t0)) + t0 / (1 - t0) + mp.log(1 - t0)) / 2
    err = abs(base - closed)
    e = mp.mpf(10) ** -9
    for u in map(mp.mpf, ("0.03", "0.1", "0.2", "0.5", "0.9")):
        x = [(u, e), (t0, mp.mpf(1))] if u < t0 else [(t0, 1 - e), (u, mp.mpf(1))]
        err = max(err, abs((functional(b, zeta, x) - base) / e - (h(u) - h(t0)) / 2))
    out.append(("P(x0) and its directional derivative, error %s" % mp.nstr(err, 2), err < mp.mpf(10) ** -6))
    # 3. controls that must fail
    ok = all(C.lower_piece(XI, "1.567", l, h, 12)[0] for l, h in C.lower_pieces(XI) if Fr(3, 10) <= l < Fr(45, 100))
    out.append(("control: (H3) is rejected at E=1.567", not ok))
    cond, ex = C.upper(XI, "1.570", "237/250", "169/500", "142337/1000000", 6000)
    out.append(("control: the bound for Phi is rejected at E=1.570 (%.2g)" % ex, not cond["Phi>0"]))
    out.append(("control: (H2) is rejected above E_loc", not C.scalar_conditions({2: Fr(7, 10), 6: Fr(3, 10)}, "1.56")["E<E_loc"]))
    return out


if __name__ == "__main__":
    for name, ok in run():
        print("ok  " if ok else "FAIL", name)
