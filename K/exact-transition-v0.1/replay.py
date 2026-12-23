#!/usr/bin/env python3
"""Reruns the interval-arithmetic certificates for the six mixtures from scratch and checks that the energy pieces fit together.
Steps for each mixture: start (theorem 1.1 of the bracket draft at the first energy), phi (theorem 1.2 at E1), pair (from below E_c to E1),
near (from the end of the lower pieces past E_c), lower (all pieces in between; slow).
Usage: replay.py [--full] [A ... F]     Without --full the step 'lower' is skipped. Output: run/<mixture>/, summary run/summary.txt. Finished steps are skipped as long as the programs and inputs are unchanged (hash in the last line of each log)."""
import sys, os, json, re, time, hashlib, glob, subprocess as sp
from fractions import Fraction as Fr
H = os.path.dirname(os.path.abspath(__file__)); V = os.path.abspath(H+'/../bracket-v0.1/verify'); sys.path.insert(0, V); sys.dont_write_bytecode = True
XI = {'A': (2, 3, 8, '3/5', '9/25', '1/25'), 'B': (2, 3, 12, '1/2', '9/20', '1/20'), 'C': (2, 3, 20, '3/10', '14/25', '7/50'), 'D': (2, 3, 12, '33/100', '11/20', '3/25'), 'E': (2, 3, 12, '39/100', '11/20', '3/50'), 'F': (2, 3, 16, '39/100', '11/20', '3/50')}
def piece(a): from certificates import lower_piece; return bool(lower_piece(*a)[0])
def start(xi, E0):
    from certificates import lower_pieces, scalar_conditions; import multiprocessing as mp
    with mp.get_context('spawn').Pool(max(1, min(9, os.cpu_count()-1))) as P: r = P.map(piece, [(xi, E0, l, h) for l, h in lower_pieces(xi)])
    s = scalar_conditions(xi, E0); return all(r) and all(s.values()), 'E0 %s: Delta < 0 on %d pieces: %s, scalar conditions %s' % (E0, len(r), all(r), s)
def run(m, *a):
    e = dict(os.environ, PYTHONPATH=H+'/code/common', PYTHONDONTWRITEBYTECODE='1', OMP_NUM_THREADS='1', VECLIB_MAXIMUM_THREADS='1'); p = sp.run([sys.executable, '-W', 'ignore', *map(str, a)], cwd=H+'/code/'+m, env=e, capture_output=True, text=True)
    return p.returncode, p.stdout+p.stderr
def digest(m):
    h = hashlib.sha256()
    for f in sorted(glob.glob(H+'/code/%s/*.*' % m)+glob.glob(H+'/code/common/*.py')+glob.glob(V+'/certificates.py')+[H+'/code/pieces.json', H+'/replay.py']): h.update(os.path.basename(f).encode()+open(f, 'rb').read())
    return h.hexdigest()[:16]
def main():
    full = '--full' in sys.argv; todo = [a for a in sys.argv[1:] if a in XI] or list(XI); info = json.load(open(H+'/code/pieces.json')); bad = 0; pr = lambda f: (f.numerator, f.denominator)
    for m in todo:
        dg = digest(m); O = '%s/run/%s/%s' % (H, m, dg); os.makedirs(O, exist_ok=True); I = info[m]; k = XI[m]; xi = {k[i]: Fr(k[i+3]) for i in range(3)}; E0, E1 = Fr(I['E0']), Fr(I['E1']); plan = [[Fr(x) for x in p[:2]] for p in json.load(open(H+'/code/%s/plan.json' % m))]
        def step(name, f):
            nonlocal bad; F = '%s/%s.log' % (O, name); t = time.time()
            if os.path.exists(F) and open(F).read().rstrip().endswith('STEP OK '+dg): res = 'ok (earlier run)'
            else: ok, s = f(); open(F, 'w').write(s.rstrip()+'\nSTEP %s %s\n' % ('OK' if ok else 'FAILED', dg)); bad += not ok; res = '%s %.0fs' % ('ok' if ok else 'FAILED', time.time()-t)
            line = '%s %-6s %s' % (m, name, res); print(line, flush=True); open(H+'/run/summary.txt', 'a').write(line+'\n')
        def phi(): c, s = run(m, 'cert_phi.py', I['E1']); return c == 0 and '양수: 통과' in s and '(True, True)' in s, s
        def pair():
            L = [[Fr(x) for x in p] for p in I['pair']]; L.sort(); ok = L[-1][1] >= E1 and all(a[1] >= b[0] for a, b in zip(L, L[1:])); T = ''
            for a, b in L: c, s = run(m, 'certup.py', *pr((a+b)/2), *pr((b-a)/2)); ok &= c == 0 and '전체 통과' in s; T += s
            lo = re.findall(r'G\* 아래 끝 \[[^,\]]*, ([-\d.e]+)\]', T); ok &= bool(lo) and float(lo[0]) < 0; return ok, T   # the first piece starts below E_c
        def near():
            c0, lo = run(m, '-c', 'import certpl_loc as c; print(c.LO, c.HI)'); LO, HI = map(Fr, lo.split()); c, s = run(m, 'certpl_loc.py', O+'/near'); P = [[Fr(x) for x in y] for y in re.findall(r'띠 \[([\d.]+), ([\d.]+)\]', s)]; top = max(p[1] for p in plan_ends); ok = c == 0 and c0 == 0 and '전체 통과' in s and bool(P) and LO == top   # exact: no gap to the lower pieces
            return ok and HI > Fr(str(I['ec'])), s+'\nlower pieces end at %s, near pieces cover [%s, %s]' % (top, LO, HI)
        def lower():
            c, s = run(m, 'certpl_run.py', 'plan.json', O+'/lower'); return c == 0 and re.search(r'요약: (\d+) / \1 조각 통과', s) is not None, s
        plan_ends = sorted([a-b, a+b] for a, b in plan); chain = plan_ends[0][0] <= E0 and all(x[1] >= y[0] for x, y in zip(plan_ends, plan_ends[1:]))
        step('chain', lambda: (chain, 'lower pieces cover [%s, %s] without gaps: %s' % (E0, plan_ends[-1][1], chain))); step('start', lambda: start(xi, E0)); step('phi', phi); step('pair', pair); step('near', near)
        if full: step('lower', lower)
    print(('ALL OK' if full else 'PARTIAL OK') if not bad else '%d step(s) FAILED' % bad, '' if full else "(step 'lower' not run; use --full)"); sys.exit(bool(bad))
if __name__ == '__main__': main()
