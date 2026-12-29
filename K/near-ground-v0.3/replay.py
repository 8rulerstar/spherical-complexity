#!/usr/bin/env python3
"""Run the numerical checks that accompany near-ground.tex. None of the proofs uses their output.
Usage: python3 -B replay.py [--full]   (--full samples more mixtures in branch_scan.py)
Each program contains its own assertions; this script reports PASS or FAIL and exits nonzero on a failure."""
import os, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
if not __debug__: sys.exit('Run without -O, the checks are assertions.')
here = os.path.dirname(os.path.abspath(__file__))
jobs = [['branch_values.py'], ['branch_scan.py'] + (['--full'] if '--full' in sys.argv else []), ['chain_bound.py'], ['figures.py'], ['window.py']]
env = dict(os.environ, PYTHONDONTWRITEBYTECODE='1', OMP_NUM_THREADS='1')
env.pop('PYTHONOPTIMIZE', None)
def one(j):
    t = time.time()
    r = subprocess.run([sys.executable, '-B', *j], cwd=os.path.join(here, 'check'), env=env, capture_output=True, text=True)
    ok = r.returncode == 0
    if '--write-logs' in sys.argv: open(os.path.join(here, 'logs', j[0][:-3] + '.txt'), 'w').write(r.stdout)
    print('%-18s %5.1fs %s' % (j[0], time.time() - t, 'PASS' if ok else 'FAIL ' + r.stderr[-400:]), flush=True)
    return ok
with ThreadPoolExecutor(4) as ex: res = list(ex.map(one, jobs))
print('%d of %d checks passed' % (sum(res), len(res))); sys.exit(0 if all(res) else 1)
