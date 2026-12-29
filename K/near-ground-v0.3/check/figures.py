"""Data for Figures 1 and 2 (uses branch_values.py, a few seconds, not certified).

Usage: python3 figures.py [--write DIR]
Without --write the data are recomputed and compared with ../figures.
"""
import os, sys
from mpmath import mp, mpf, nstr
from branch_values import two_plus_p, branch, point, at_energy, Sigma, bisect

mp.dps = 25
here = os.path.dirname(os.path.abspath(__file__))
out = {}
for name, p, lam in (('frsb', 6, mpf(7) / 16), ('rs', 6, mpf(1) / 10)):
    m, tb = two_plus_p(p, lam)
    parts = branch(m, tb)
    kind = parts[-1][0]
    assert len(parts) == 1 and kind == name.upper()
    Eth, E0 = point(m, kind, parts[0][1])['E'], point(m, kind, parts[0][2])['E']
    q = at_energy(m, parts, (Eth + E0) / 2)
    end = 1 + q['L'] / q['beta']
    rows = ['t phi Gamma']
    for i in range(141):
        t = end * i / 140
        G = m.phi(t) if 0 < t <= q['tc'] or (t == 0 < q['tc']) else q['L'] + q['beta'] * (1 - t)
        rows.append(' '.join(nstr(v, 8) for v in (t, m.phi(t), G)))
        assert i == 0 or abs(G - last) < 0.06  # Gamma is continuous
        last = G
        if t > 1:
            assert G < m.phi(t)               # condition (I+) at the sampled radii
    out[f'gamma-{name}.dat'] = rows
    rows = ['E S']
    for i in range(61):
        r = point(m, kind, parts[0][1] + (parts[0][2] - parts[0][1]) * i / 60)
        rows.append(nstr(r['E'], 10) + ' ' + nstr(max(r['S'], mpf(0)) * 1000, 8))
        s = Sigma(m, r['E'])
        assert abs(s - r['S']) < 1e-18 if name == 'rs' else s > r['S']
    out[f'S-{name}.dat'] = rows
    if name == 'frsb':
        Ez = bisect(lambda e: Sigma(m, e), E0, E0 + mpf('0.02'))
        out['Sigma-frsb.dat'] = ['E S'] + [nstr(e, 10) + ' ' + nstr(max(Sigma(m, e), mpf(0)) * 1000, 8)
                                          for e in (Eth + (Ez - Eth) * i / 60 for i in range(61))]
    print(name, 'E_th', nstr(Eth, 9), 'E_0', nstr(E0, 9), 't_c', nstr(q['tc'], 6), 'end radius', nstr(end, 6),
          'zero of Sigma', nstr(Ez, 9) if name == 'frsb' else 'E_0')
if '--write' in sys.argv:
    d = sys.argv[sys.argv.index('--write') + 1]
    for f, rows in out.items():
        open(os.path.join(d, f), 'w').write('\n'.join(rows) + '\n')
else:
    for f, rows in out.items():
        old = open(os.path.join(here, '..', 'figures', f)).read().split('\n')[:-1]
        assert len(old) == len(rows) and old[0] == rows[0], f
        for a, b in zip(old[1:], rows[1:]):
            assert all(abs(float(u) - float(v)) < 1e-6 for u, v in zip(a.split(), b.split())), (f, a, b)
print('OK')
