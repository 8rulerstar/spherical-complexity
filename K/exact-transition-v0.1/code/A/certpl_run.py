"""A 모형의 에너지 구간 [Ea, Eb] 전체 인증. 조각마다: 상수(H1,H2,H3,H6), Delta<0 (양 끝 E, 필요한 q' 밖. Delta 는 E^2 에 일차라 사이도 음수), 스칼라 조건(위 끝), (H5) 를 필요한 q' 에서.
사용: certpl_run.py 계획.json 결과폴더 [제한초]. 끝난 조각은 결과폴더의 json 으로 건너뜀."""
import sys, os, json, time, numpy as np, multiprocessing as mp
from fractions import Fraction as Fr
def w_const(a):
    # certpl_E 는 모듈의 수 체계를 바꿔 끼우므로 반드시 새 프로세스에서 한 번만 쓴다
    import subprocess; e0, d, q0, out = a; r = subprocess.run([sys.executable, '-W', 'ignore', 'certpl_E.py', *map(str, [*e0, *d, *q0]), out], capture_output=True, text=True); assert r.returncode == 0, r.stderr[-300:]; return r.stdout.strip()
def w_delta(a):
    E, lo, hi = Fr(*a[0]), Fr(*a[1]), Fr(*a[2]); sys.path.insert(0, '../../../bracket-v0.1/verify'); from certificates import lower_piece; return bool(lower_piece({2: Fr(3, 5), 3: Fr(9, 25), 8: Fr(1, 25)}, E, lo, hi)[0])
def w_scalar(a): sys.path.insert(0, '../../../bracket-v0.1/verify'); from certificates import scalar_conditions; return bool(all(scalar_conditions({2: Fr(3, 5), 3: Fr(9, 25), 8: Fr(1, 25)}, Fr(*a)).values()))
def w_band(a): import certpl_bb; r = certpl_bb.job(a); return [float(x) if not isinstance(x, np.ndarray) else x.tolist() for x in r]
def call(x): return x[0](x[1])
if __name__ == '__main__':
    sys.path.insert(0, '../../../bracket-v0.1/verify'); from certificates import lower_pieces; from certpl_bb import bands
    plan = json.load(open(sys.argv[1])); out = sys.argv[2]; os.makedirs(out, exist_ok=True); T0 = time.time(); lim = float(sys.argv[3]) if len(sys.argv) > 3 else 1e9; pr = lambda f: [f.numerator, f.denominator]; xi = {2: Fr(3, 5), 3: Fr(9, 25), 8: Fr(1, 25)}
    import hashlib; HS = {f: hashlib.sha256(open(f, 'rb').read()).hexdigest()[:16] for f in ('certpl_const.py', 'certpl_E.py', 'certpl_bb.py', 'certpl_run.py')}; ed = [(Fr(c[0])-Fr(c[1]), Fr(c[0])+Fr(c[1])) for c in plan]
    assert all(a[1] >= b[0] for a, b in zip(ed, ed[1:])), '에너지 조각 사이에 틈'; print('계획 [%s, %s] %d 조각, 틈 없음. 코드 해시 %s' % (ed[0][0], ed[-1][1], len(ed), HS), flush=True)
    with mp.get_context('spawn').Pool(10) as P:
        for c in plan:
            E0, d, q0, qa, qb = [Fr(x) for x in c]; nm = 'E%s_%s' % (str(E0).replace('/', '-'), str(d).replace('/', '-')); f = '%s/%s.json' % (out, nm)
            if os.path.exists(f):
                assert json.load(open(f))['hash'] == HS, '다른 코드로 만든 결과가 있음: '+f
                continue
            if time.time()-T0 > lim: print('시간 제한으로 멈춤', nm); break
            t = time.time(); npz = '%s/%s.npz' % (out, nm); pcs = [(l, h) for l, h in lower_pieces(xi) if h <= qa or l >= qb]; assert not any(l < x < h for l, h in lower_pieces(xi) for x in (qa, qb))
            rs = P.map_async(call, [(w_scalar, pr(E0+d))]); rd = P.map_async(call, [(w_delta, (pr(E), pr(l), pr(h))) for E in (E0-d, E0+d) for l, h in pcs], chunksize=4)
            try: info = P.apply(w_const, ((pr(E0), pr(d), pr(q0), npz),))
            except AssertionError as e: print(nm, '상수 실패', e, flush=True); continue
            n = max(4, int((qb-qa)*200)); R = P.map(call, [(w_band, (npz, i, a, h, 1_000_000)) for i, (a, h) in enumerate(bands(float(qa), float(qb), n))][::-1], chunksize=1); D = rd.get(); S = rs.get()[0]; bad = [r for r in R if not r[4]]; ok = S and all(D) and not bad
            line = '%s | 스칼라 %s | Delta<0 [%s,%s] 밖, 양 끝 E: %s (%d 조각) | (H5) %d 띠 상자 %d 최대 상계 %.2e %s | %.0fs' % (info, S, qa, qb, all(D), len(D), n, sum(r[3] for r in R), max(r[5] for r in R), '통과' if not bad else '실패 %s' % [(round(r[1], 4), r[3], np.round(r[6], 5).tolist()) for r in bad[:3]], time.time()-t); print('OK ' if ok else '실패 ', line, flush=True)
            if ok: json.dump(dict(hash=HS, E0=str(E0), d=str(d), q0=str(q0), Q=[str(qa), str(qb)], line=line, boxes=[[r[1], r[2], r[3], r[5]] for r in R]), open(f, 'w'), ensure_ascii=False)
    done = [c for c in plan if os.path.exists('%s/E%s_%s.json' % (out, str(Fr(c[0])).replace('/', '-'), str(Fr(c[1])).replace('/', '-')))]; print('요약: %d / %d 조각 통과%s, %.0fs' % (len(done), len(plan), '. 구간 전체 인증' if len(done) == len(plan) else '', time.time()-T0), flush=True)
