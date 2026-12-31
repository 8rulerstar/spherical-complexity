#!/usr/bin/env python3
"""Replay for the draft. Default (about a minute): checks the recorded intervals and re-proves a sample.
--full: re-proves every interval of every mixture (about 17 minutes on 8 cores of a 2024 desktop).
Needs python-flint, numpy, scipy, mpmath. Never writes into this folder."""
import argparse, glob, hashlib, json, os, random, re, shutil, subprocess, sys, tempfile
HERE = os.path.dirname(os.path.abspath(__file__)); U = 10**9
CODE = ('cert_yi_all.py', 'cert_yi.py', 'cert_y.py', 'cert_x3.py', 'cert_x2.py', 'cert_x.py')
def env(): return dict(os.environ, OMP_NUM_THREADS='1', PYTHONDONTWRITEBYTECODE='1')
def run(cmd, cwd): return subprocess.run([sys.executable, '-W', 'ignore'] + cmd, cwd=cwd, env=env(), capture_output=True, text=True)
def fail(msg): print('FAILED:', msg); sys.exit(1)
def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--full', action='store_true'); ap.add_argument('--workers', type=int, default=max(1, min(8, (os.cpu_count() or 2) - 1))); ap.add_argument('--sample', type=int, default=2, help='intervals re-proved per mixture')
    a = ap.parse_args(); ver = hashlib.sha256(b''.join(open(os.path.join(HERE, 'cert', f), 'rb').read() for f in CODE)).hexdigest()[:12]
    log = open(os.path.join(HERE, 'logs', 'run.log')).read(); ends = {}
    for n, p1, lo, hi in re.findall(r'^(\S+) 끝점: T\((\d+)\)>0 True, T\((\d+)\)>0 True, T\((\d+)\)<0 True', log, re.M): ends[n] = tuple(map(int, (p1, lo, hi)))
    if len(ends) != 11: fail('11 mixtures expected in logs/run.log')
    print('program version', ver); jobs = []
    for n, (p1, lo, hi) in sorted(ends.items()):
        good = []
        for line in open(os.path.join(HERE, 'logs', 'cert_yi_%s.jsonl' % n)):
            z = json.loads(line)
            if z['ver'] != ver: fail('%s: recorded with program version %s' % (n, z['ver']))
            r = z['rec']
            if z['ok']:
                if r['X0'] != 'ok' or not all(str(r[k]).startswith('ok') for k in ('id', 'L1', 'L2', 'U12', 'U0')): fail('inconsistent record')
                good.append((z['a'], z['b']))
        x = p1; used = 0; best = dict()
        for s, t in good: best[s] = max(t, best.get(s, 0))
        while x < hi:
            if x not in best: fail('%s: gap at %d' % (n, x))
            x = best[x]; used += 1
        print('%-10s intervals %4d cover [%.9f, %.9f], beyond the zero of T' % (n, used, p1 / U, x / U)); random.seed(n); jobs += [(n, *random.choice(sorted(best.items()))) for _ in range(a.sample)]
    for f in ('identities.py', 'table.py'):
        r = run([os.path.join(HERE, 'check', f)], HERE)
        if r.returncode: fail(f + '\n' + r.stderr[-800:])
        if f == 'identities.py': print(r.stdout.strip())
        elif r.stdout.split() != open(os.path.join(HERE, 'sections', 'table.tex')).read().replace(r'\hline', '').split(): fail('table.tex differs')
        else: print('Table 1 reproduced')
    with tempfile.TemporaryDirectory() as d:
        for f in glob.glob(os.path.join(HERE, 'cert', '*')):
            if os.path.isfile(f): shutil.copy(f, d)
        shutil.copy(os.path.join(HERE, 'logs', 'run.log'), d); r = run(['gs.py'], d); print('ground state data (Section 4.4): %d of 11 OK' % r.stdout.count(' OK'))
        if r.stdout.count(' OK') != 11: fail('gs.py\n' + r.stdout + r.stderr[-800:])
        if a.full:
            for n in sorted(ends):
                r = subprocess.run([sys.executable, '-W', 'ignore', 'cert_yi_all.py', str(a.workers)], cwd=d, env=dict(env(), YMIX=n), capture_output=True, text=True)
                ok = '덮음 True' in r.stdout and '끝점: T(%d)>0 True, T(%d)>0 True, T(%d)<0 True' % ends[n] in r.stdout and '가지 연결 실패 수 0' in r.stdout; print(n, 'all intervals re-proved' if ok else r.stdout + r.stderr[-800:], flush=True)
                if not ok: fail(n)
        else:
            code = "import sys,json\nfrom cert_yi_all import *\nif __name__=='__main__':\n a,b=int(sys.argv[1]),int(sys.argv[2]);print(json.dumps(job((a,b))[2]))"
            open(os.path.join(d, 'one.py'), 'w').write(code)
            from concurrent.futures import ThreadPoolExecutor
            def one(j): return j, subprocess.run([sys.executable, '-W', 'ignore', 'one.py', str(j[1]), str(j[2])], cwd=d, env=dict(env(), YMIX=j[0]), capture_output=True, text=True)
            with ThreadPoolExecutor(a.workers) as ex: res = list(ex.map(one, jobs))
            for j, r in res:
                if r.stdout.strip() != 'true': fail('interval %s: %s' % (j, r.stdout + r.stderr[-800:]))
            print('%d sampled intervals re-proved' % len(res))
    print('ALL CHECKS PASSED')
if __name__ == '__main__': main()
