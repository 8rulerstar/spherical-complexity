#!/usr/bin/env python3
"""Replay for the draft (about a minute). Runs a sample of the check scripts that the text cites, one after
another, and prints the exit code, the time and the last line of output of each. The scripts are numerical
checks in high precision arithmetic, they are not part of any proof. Needs mpmath, numpy, scipy.
Never writes into this folder. Usage: python3 replay.py"""
import os, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); CHECK = os.path.join(HERE, 'check'); LIMIT = 90
RUNS = [('fp1/v1_exact.py', []), ('fp2/v1_reduction.py', []), ('fp2/v6_c2.py', ['4', '.6', '2560']),
        ('lemAR/r1_pair.py', []), ('lemAR/r3_deriv.py', []), ('gapM/m3b_exact.py', []),
        ('fp3/v5_c1.py', []), ('fp3/v3b_coef.py', []), ('gapK/s4_const.py', []),
        ('lemDC/s8c_max.py', ['4', '.6', '.45', '641']), ('x1_parity/t1_check.py', []),
        ('m9_parsec/s4_c2c3_parity.py', []), ('x3_delta/d2_endpoint.py', []), ('E/identities.py', [])]
def main():
    env = dict(os.environ, OMP_NUM_THREADS='1', PYTHONDONTWRITEBYTECODE='1'); bad = 0; t00 = time.time()
    for f, args in RUNS:
        d, n = os.path.split(os.path.join(CHECK, f)); t0 = time.time()
        try:
            r = subprocess.run([sys.executable, '-W', 'ignore', n] + args, cwd=d, env=env, capture_output=True, text=True, timeout=LIMIT)
            code = r.returncode; lines = [l for l in (r.stdout if code == 0 else r.stdout + r.stderr).split('\n') if l.strip()]
        except subprocess.TimeoutExpired:
            code = 'timeout'; lines = []
        bad += code != 0
        print('%-30s exit %-7s %5.1fs | %s' % (' '.join([f] + args), code, time.time() - t0, (lines[-1].strip() if lines else '')[:150]), flush=True)
    print('%d of %d scripts ran to the end, %.0fs' % (len(RUNS) - bad, len(RUNS), time.time() - t00))
    print('ALL RAN' if not bad else 'FAILED'); sys.exit(1 if bad else 0)
if __name__ == '__main__': main()
