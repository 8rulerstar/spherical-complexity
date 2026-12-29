"""High-precision (non-certified) values for the table and the example of Section 6.

Usage: python3 branch_values.py        (standard library and mpmath, a few seconds)

A mixture is given by the weights of xi'(t) = sum_p w_p t^(p-1), sum w_p = 1.
Every table entry is computed at two working precisions and the run stops if
the two disagree at 30 digits.
"""
from mpmath import mp, mpf, sqrt, log, quad, nstr


class Mixture:
    def __init__(self, weights):
        self.w = [(p, mpf(c)) for p, c in weights]
        assert abs(sum(c for _, c in self.w) - 1) < mpf(10) ** (-mp.dps + 5)
        self.X = self.xi(1)
        self.B = self.d(1, 2)
        self.d0 = sum(c for p, c in self.w if p == 2)

    def xi(self, t):
        return sum(c / p * mpf(t) ** p for p, c in self.w)

    def d(self, t, k):
        """k-th derivative of xi, k >= 1."""
        s = mpf(0)
        for p, c in self.w:
            if p >= k:
                for i in range(1, k):
                    c = c * (p - i)
                s += c * mpf(t) ** (p - k)
        return s

    def phi(self, t):
        return 1 / sqrt(self.d(t, 2))

    def curv(self, t):
        """Has the sign of phi''(t)."""
        return 3 * self.d(t, 3) ** 2 - 2 * self.d(t, 2) * self.d(t, 4)

    def rs(self, L):
        b = 1 / L - L
        return dict(branch='RS', tc=mpf(0), L=L, beta=b, E=L + b * self.X,
                    S=(-2 * log(L) - 1 + L**2 - b**2 * self.X) / 2)

    def frsb(self, t):
        F, d, g = self.phi(t), 1 - t, 1 - self.d(t, 1)
        A = self.X - self.xi(t) - d * self.d(t, 1)
        L = d / (g * F)
        b = (F - L) / d
        I = quad(lambda s: sqrt(self.d(s, 2)), [0, t]) if t > 0 else mpf(0)
        return dict(branch='FRSB', tc=t, L=L, beta=b, E=I + b * A + L * g,
                    S=(log(F / L) - 1 + L / F - b**2 * A) / 2)


def bisect(f, a, b):
    """Zero of f on [a, b]; f(a) and f(b) have opposite signs."""
    a, b = mpf(a), mpf(b)
    sa = f(a) > 0
    assert sa != (f(b) > 0)
    for _ in range(int(3.4 * mp.dps) + 5):
        m = (a + b) / 2
        if (f(m) > 0) == sa:
            a = m
        else:
            b = m
    return (a + b) / 2


def branch(m, tb):
    """End points of the branch: list of (kind, start, end), E_th first."""
    edge = 1 / sqrt(m.B)
    frsb_S = lambda t: m.frsb(t)['S']
    if m.d0 * m.B < 1:
        lo = sqrt(m.d0) if m.d0 > 0 else edge / 1000
        if m.rs(lo)['S'] <= 0:
            return [('RS', edge, bisect(lambda L: m.rs(L)['S'], lo, edge))]
        parts, t0 = [('RS', edge, lo)], mpf(0)
    else:
        parts = []
        t0 = bisect(lambda t: m.frsb(t)['L'] ** 2 * m.B - 1, 0, tb) if m.d0 * m.B > 1 else mpf(0)
    return parts + [('FRSB', t0, bisect(frsb_S, t0, tb))]


def point(m, kind, s):
    return m.rs(s) if kind == 'RS' else m.frsb(s)


def at_energy(m, parts, E):
    for kind, a, b in parts:
        if point(m, kind, b)['E'] >= E:
            return point(m, kind, bisect(lambda s: point(m, kind, s)['E'] - E, a, b))
    raise ValueError


def Eb(m):
    return (1 + m.X * (m.B - 1)) / sqrt(m.B)


def Sigma(m, E):
    """Annealed exponent."""
    if E <= Eb(m):
        return log(m.B) / 2 - (m.B - 1) * E**2 / (2 * (1 + m.X * (m.B - 1)))
    # L + (1/L - L) X = E, smaller root of (1-X) L^2 - E L + X = 0
    L = (E - sqrt(E**2 - 4 * m.X * (1 - m.X))) / (2 * (1 - m.X))
    assert 0 < L < 1 / sqrt(m.B)
    return m.rs(L)['S']


def two_plus_p(p, lam):
    m = Mixture([(2, lam), (p, 1 - mpf(lam))])
    tb = (2 * (p - 3) * mpf(lam) / (p * (p - 1) * (1 - mpf(lam)))) ** (mpf(1) / (p - 2))
    return m, tb


def lam_1(p):
    """Weight at which S vanishes exactly at the junction."""
    f = lambda l: Mixture([(2, l), (p, 1 - l)]).rs(sqrt(l))['S']
    return bisect(f, mpf(1) / 1000, mpf(1) / (p - 2))


def row(p, lam, where):
    num, den = lam
    m, tb = two_plus_p(p, mpf(num) / den)
    parts = branch(m, tb)
    Eth, E0 = point(m, *parts[0][:2])['E'], point(m, parts[-1][0], parts[-1][2])['E']
    Et = point(m, *parts[-1][:2])['E'] if len(parts) == 2 else None
    E = ((Et if where == 'FRSB' else Eth) + E0) / 2
    q = at_energy(m, parts, E)
    return dict(Eth=Eth, Eb=Eb(m), Et=Et, E0=E0, E=E, tc=q['tc'], beta=q['beta'],
                L=q['L'], S=q['S'], Sigma=Sigma(m, E)), q['branch']


ROWS = [(6, (1, 10), 'mid'), (4, (9, 20), 'FRSB'), (4, (7, 10), 'mid'), (6, (7, 16), 'mid')]


def fixed(v, n):
    """v >= 0 rounded to n decimals."""
    k = int(mp.nint(v * mpf(10) ** n))
    return f'{k // 10**n}.{k % 10**n:0{n}d}'


def table():
    print('Table: 2+p mixtures, non-certified high-precision evaluation')
    cells = {}
    for p, lam, where in ROWS:
        res = []
        for dps in (45, 60):
            mp.dps = dps
            res.append(row(p, lam, where))
        (r1, _), (r, kind) = res
        for k in r:
            if r[k] is not None:
                assert abs(r[k] - r1[k]) < mpf(10) ** -30, (p, lam, k)
        print(f'2+{p}, lambda = {lam[0]}/{lam[1]}, point on the {kind} branch')
        for k in r:
            if r[k] is not None:
                n = 10 if k in ('S', 'Sigma') else 8
                print(f'   {k:6s} {fixed(r[k], n):>14s}   {nstr(r[k], 32)}')
                cells.setdefault(k, []).append(fixed(r[k], n))
            else:
                cells.setdefault(k, []).append('--')
    print('Rows as printed in the paper')
    for k, c in cells.items():
        print(f'   {k:6s} ' + ' & '.join(c))
    print('Transition weights: p, lambda_1(p), 1/(p-2), lambda_*(p)')
    for p in (4, 6):
        print('  ', p, nstr(lam_1(p), 12), nstr(mpf(1) / (p - 2), 12),
              nstr(mpf(p * (p - 1)) / (p * (p - 1) + 2 * (p - 3)), 12))


def extra_component():
    mp.dps = 40
    eps = mpf(10) ** -7
    m = Mixture([(2, mpf(3) / 10), (6, mpf(7) / 10 - eps), (200, eps)])
    ref, tref = two_plus_p(6, mpf(3) / 10)
    n = 2000
    signs = [m.curv(mpf(i) / n) > 0 for i in range(1, n + 1)]
    changes = [i for i in range(1, n) if signs[i] != signs[i - 1]]
    assert len(changes) == 1 and not signs[0]
    i = changes[0]
    tb = bisect(m.curv, mpf(i) / n, mpf(i + 1) / n)
    print('2+6+200, weights 3/10, 7/10-1e-7, 1e-7')
    print('   sign changes of phi\'\' on the grid i/2000 in (0,1]:', len(changes), ' t_b =', nstr(tb, 10))
    parts, pref = branch(m, tb), branch(ref, tref)
    print('   branches:', [k for k, _, _ in parts])
    e = lambda mm, pp: (point(mm, *pp[0][:2])['E'], point(mm, pp[-1][0], pp[-1][2])['E'])
    print('   E_th, E_0          ', *[nstr(v, 14) for v in e(m, parts)])
    print('   E_th, E_0 for 2+6  ', *[nstr(v, 14) for v in e(ref, pref)])
    fail, total, first = 0, 0, []
    for kind, a, b in parts:
        for j in range(41):
            q = point(m, kind, a + (b - a) * j / 40)
            rho = q['L'] / q['beta']
            bad = [1 + rho * k / 400 for k in range(1, 400)
                   if q['L'] - q['beta'] * rho * k / 400 >= m.phi(1 + rho * k / 400)]
            total += 1
            fail += bool(bad)
            if bad:
                first.append(bad[0])
    print(f'   (I+) fails at {fail} of {total} sampled points;',
          'smallest radii with Gamma >= phi lie in', nstr(min(first), 6), nstr(max(first), 6))


if __name__ == '__main__':
    table()
    extra_component()
