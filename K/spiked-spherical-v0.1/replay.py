#!/usr/bin/env python3
"""Recompute the numbers quoted in spiked.tex and compare them with the text.
Floating point except traps.py (interval arithmetic) and limit_check.py (exact algebra). None of the proofs uses this output,
except the regularity check and the table in Appendix A (traps.py) and the algebra in Section 3 (limit_check.py).
Usage: python3 -B replay.py [--quick]   (--quick skips the 71-point grid and the iteration)"""
import re, subprocess, sys, time, os
from concurrent.futures import ThreadPoolExecutor
if not __debug__: sys.exit('Run without -O, the checks are assertions.')
here = os.path.dirname(os.path.abspath(__file__)); quick = '--quick' in sys.argv
NUM = r'[-+]?\d*\.?\d+(?:e[-+]?\d+)?'
def near(a, b, tol): assert abs(a - b) <= tol, (a, b, tol)
def nums(s): return [float(x) for x in re.findall(NUM, s)]

def limit_check(o): assert '= 0' in o and o.strip().endswith('0')
def proofcheck(o):
    a = o.splitlines()[0]; near(float(re.search('annealed (%s)' % NUM, a)[1]), .0269513, 1e-7); near(float(re.search('pinned (%s)' % NUM, a)[1]), -.0056008, 1e-7)
    assert 'quadratic 45/256' in a and 'loss 25/768' in a
def traps(o):
    iv = [[float(x) for x in re.findall(NUM, l.split('[')[1])] for l in o.splitlines()]; assert len(iv) == 10
    for r, (A, B) in ((0, (.0050326, .0034066)), (5, (.0011080, -.0005506))):
        assert iv[r + 1][1] < 1
        for row, v in ((3, A), (4, B)):
            for e in iv[r + row]: assert int(e * 1e7) == round(v * 1e7), (e, v)
def slice_(o):
    rows = [nums(l.split(')')[1]) for l in o.splitlines() if l.startswith('(')]; assert len(rows) == 12
    for r in rows: near(r[2], r[3], 2e-6); assert r[2] <= r[4] + 1e-9 and r[4] <= r[5] + 1e-9
def replica(o):
    n = 0; t = {}
    for l in o.splitlines()[1:]:
        h = l.split(); q = [float(x) for x in re.findall(r'np\.float64\((%s)\)' % NUM, l)] or [float(b) for a, b in re.findall(r'\((%s), (%s)\)' % (NUM, NUM), l)]
        if q: n += 1; assert float(h[3]) >= max(q) - 2e-5, l
        t[h[0], h[1]] = float(h[2]), float(h[3]), q
    assert n == 17, n
    for k, a, g, r in (('0.35', '0.4'), .24045, .23940, .23935), (('0.50', '0.4'), .08195, .06117, .05453), (('0.50', '0.8'), .09695, .08592, .08382), (('0.50', '1.2'), .07195, .06667, .06632):
        near(t[k][0], a, 1e-5); near(t[k][1], g, 1e-5); assert min(abs(x - r) for x in t[k][2]) < 1.1e-5
def jlm(o): assert nums(o.splitlines()[1].split('<=')[1])[0] < 1.7990
def gapsize(o):
    v = [re.findall(r"'(%s)'" % NUM, l.split('replica:')[1]) for l in o.splitlines()]
    near(float(v[0][0]), 7.5e-9, 5e-11); near(float(v[1][0]), 4.1e-6, 5e-8); near(float(v[0][1]), 5.2e-11, 5e-13); near(float(v[1][1]), 1.1e-7, 5e-9)
def counter(o):
    m = re.search('replica (%s) F\\(x\\) (%s) sup F (%s)' % (NUM, NUM, NUM), o); near(float(m[1]), .00464, 5e-6); near(float(m[3]), .00474, 1e-5)
seen = []
def grid(o):
    for l in o.splitlines():
        assert 'failed' not in l; seen.append(l)
        assert abs(float(re.search(r'F-v (\S+)', l)[1])) <= 2.5e-10 and float(re.search(r'sup-F (\S+)', l)[1]) <= 1e-9, l
def frame(vals):
    def f(o):
        g = [float(re.search(r'max found-Psi=(\S+)', l)[1]) for l in o.splitlines()]; assert len(g) == 3
        for x, (lo, hi) in zip(g, vals): assert lo <= x <= hi, (x, lo, hi)
    return f
jobs = [('limit_check.py', [], limit_check), ('proofcheck.py', [], proofcheck), ('traps.py', [], traps), ('slice.py', [], slice_), ('replica.py', [], replica), ('jlm.py', [], jlm), ('gapsize.py', [], gapsize), ('counter.py', [], counter), ('maxima.py', [], lambda o: None)]
if not quick:
    jobs += [('limit_grid.py', [m], grid) for m in '0.25 0.30 0.35 0.40 0.45 0.50 0.53 0.55'.split()]
    jobs += [('iterate.py', 'frame .1 1.5 1.2'.split(), frame([(7.5e-11, 9e-11), (-1e-9, 1e-11), (-1e-9, 1e-11)])),
             ('iterate.py', 'frame .2 -1 1.6'.split(), frame([(1.0e-4, 1.1e-4), (4.4e-5, 4.6e-5), (2.1e-5, 2.2e-5)]))]
env = dict(os.environ, PYTHONDONTWRITEBYTECODE='1', OMP_NUM_THREADS='1')
def one(j):
    s, a, chk = j; t = time.time(); r = subprocess.run([sys.executable, '-B', s, *a], cwd=os.path.join(here, 'check'), env=env, capture_output=True, text=True)
    name = '_'.join([s, *a])
    try:
        assert r.returncode == 0, r.stderr[-400:]
        chk(r.stdout); ok = 'PASS'
    except Exception as e: ok = 'FAIL %s %r' % (type(e).__name__, e)
    if '--write-logs' in sys.argv: open(os.path.join(here, 'logs', name + '.txt'), 'w').write(r.stdout)
    print('%-34s %5.1fs %s' % (name, time.time() - t, ok), flush=True); return ok == 'PASS'
with ThreadPoolExecutor(min(4, os.cpu_count() or 1)) as ex: res = list(ex.map(one, jobs))
if not quick:
    ok = len(seen) == 71; print('grid points', len(seen), 'PASS' if ok else 'FAIL'); res.append(ok)
print('%d of %d checks passed' % (sum(res), len(res))); sys.exit(0 if all(res) else 1)
