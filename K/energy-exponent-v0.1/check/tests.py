"""Tests of the certificate programs (not part of the proof), run on temporary copies. About 4 minutes with 6 workers.
1. cert/cert_yi_test.py with several seeds: bounds against direct evaluation. Expected: 0 mismatches.
2. One interval with T replaced by T-s, s=1e-4, 1e-5, 1e-7. Expected: rejected.
3. cert_yi.py altered in one place. Expected: the random tests report mismatches or stop."""
import os, re, shutil, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
CERT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'cert')
ALTER = [('multiplier of mu, sign', '(t+x[6])/r2', '(t-x[6])/r2'), ('multiplier of rho, sign', '-x[3]*r2/sp,(t', 'x[3]*r2/sp,(t'),
         ('bound h, 1% too small', '-x[5]*o.h-x[6]', '-x[5]*o.h*A(99)/100-x[6]'), ('variance in Sigma', 'det=X*(B+1)-1;return half', 'det=X*B-1;return half'),
         ('range of q cut', 'A((z0+e0).lower()),A(1)', 'A((z0+e0).lower()),A(9)/10'), ('mixed second derivative dropped', '+abs(h-a-b)', ''), ('sigma_tau', '+v[5]*2*c[0]', '+v[5]*c[0]')]
def call(cwd, *a):
    r = subprocess.run([sys.executable, '-B', '-W', 'ignore', *a], cwd=cwd, env=dict(os.environ, OMP_NUM_THREADS='1'), capture_output=True, text=True)
    return ((r.stdout.strip() or r.stderr.strip() or 'no output').splitlines()[-1], r.returncode)
def bad(out):
    m = re.search(r'어긋남 (\d+)$', out[0]); return int(m.group(1)) if m and out[1] == 0 else None
def main(workers):
    ok = True
    with tempfile.TemporaryDirectory() as d, ThreadPoolExecutor(workers) as ex:
        dirs = {}
        for i, z in enumerate([None] + ALTER):
            q = dirs[i] = os.path.join(d, 'c%d' % i); shutil.copytree(CERT, q, ignore=shutil.ignore_patterns('__pycache__'))
            if z:
                f = os.path.join(q, 'cert_yi.py'); s = open(f).read(); assert s.count(z[1]) == 1, z[0]; open(f, 'w').write(s.replace(z[1], z[2]))
        A = [(s, ex.submit(call, dirs[0], 'cert_yi_test.py', str(s))) for s in (0, 1, 2, 3, 8, 9)]
        B = [(s, ex.submit(call, dirs[0], 'cert_yi.py', '.9', '0.00002', *([s] if s else []))) for s in (None, '-0.0001', '-0.00001', '-0.0000001')]
        C = [(z[0], s, ex.submit(call, dirs[i], 'cert_yi_test.py', str(s))) for i, z in enumerate(ALTER, 1) for s in (1, 10)]
        for s, f in A:
            b = bad(f.result()); ok &= b == 0; print('random test, seed', s, ':', b, 'mismatches', flush=True)
        for s, f in B:
            t = re.search(r'\] (True|False) ', f.result()[0]).group(1); ok &= (t == 'True') == (s is None); print('one interval,', 'T shifted by ' + s if s else 'unchanged', ':', 'accepted' if t == 'True' else 'rejected', flush=True)
        seen = {}
        for n, s, f in C: seen.setdefault(n, []).append(bad(f.result()))
        for n, v in seen.items(): hit = any(x is None or x > 0 for x in v); ok &= hit; print('altered code,', n, ':', 'detected' if hit else 'NOT DETECTED', v, flush=True)
    print('AS EXPECTED' if ok else 'UNEXPECTED RESULT'); return ok
if __name__ == '__main__': sys.exit(0 if main(int(sys.argv[1]) if len(sys.argv) > 1 else 6) else 1)
