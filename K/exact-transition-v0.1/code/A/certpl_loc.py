"""E_c 바로 아래의 인증: 1.57225 <= E < E_c 인 모든 E.
 [먼 부분] q0 = 53/100, q' in [1/10, 53/100] u [543/1000, 37/50] (certpl_E.py, certpl_bb.py).  [띠] q0 = q*(E), q' in [53/100, 543/1000], N 밖 (certpl_peak.py, certpl_bbs.py).
 [N] |y_i| <= 1/500: R_pl <= G*(E) (certpl_near.py).  [E_c] G*(E_c) = 0, dG*/dE > 0.  [나머지 q'] Delta < 0 과 스칼라 조건.  E 조각은 모두 E_hi > E_c 까지 덮음.
사용: certpl_loc.py 결과폴더"""
import sys, os, json, time, math, hashlib, subprocess, numpy as np, multiprocessing as mp
from fractions import Fraction as Fr
from certpl_run import w_const, w_delta, w_scalar, w_band, call
pr = lambda f: [f.numerator, f.denominator]
LO, HI = Fr('1.57225'), Fr('1.57228522'); QA, Q1, Q2, QB = Fr(1, 10), Fr(53, 100), Fr(543, 1000), Fr(37, 50); AN = Fr(1, 500)
FAR = [LO+(HI-LO)*i/4 for i in range(5)]; SLAB = [LO, Fr('1.5722692'), Fr('1.5722792'), Fr('1.5722832'), HI]
def sh(a): r = subprocess.run([sys.executable, '-W', 'ignore', *map(str, a)], capture_output=True, text=True); assert r.returncode == 0, r.stderr[-400:]; return r.stdout.strip()
def w_sh(a): return sh(a)
def w_slab(a): import certpl_bbs; r = certpl_bbs.job(a); return [float(x) if not isinstance(x, np.ndarray) else x.tolist() for x in r]
if __name__ == '__main__':
    sys.path.insert(0, '../../../bracket-v0.1/verify'); from certificates import lower_pieces
    out = sys.argv[1]; os.makedirs(out, exist_ok=True); t0 = time.time(); xi = {2: Fr(3, 5), 3: Fr(9, 25), 8: Fr(1, 25)}; HS = {f: hashlib.sha256(open(f, 'rb').read()).hexdigest()[:16] for f in ('certpl_const.py', 'certpl_E.py', 'certpl_bb.py', 'certpl_run.py', 'certpl_peak.py', 'certpl_bbs.py', 'certpl_near.py', 'certpl_match.py', 'certpl_loc.py')}
    cd = lambda l: [((a+b)/2, (b-a)/2) for a, b in zip(l, l[1:])]; far, slab = cd(FAR), cd(SLAB); say = lambda *a: print(*a, flush=True); res = {}; ok = True; say('코드 해시', HS)
    with mp.get_context('spawn').Pool(10) as P:
        pcs = [(l, h) for l, h in lower_pieces(xi) if h <= QA or l >= QB]; assert not any(l < x < h for l, h in lower_pieces(xi) for x in (QA, QB))
        rS = P.map_async(call, [(w_scalar, pr(HI))]); rD = P.map_async(call, [(w_delta, (pr(E), pr(l), pr(h))) for E in (LO, HI) for l, h in pcs], chunksize=4)
        rF = [P.apply_async(w_const, ((pr(E), pr(d), pr(Q1), '%s/far%d.npz' % (out, i)),)) for i, (E, d) in enumerate(far)]
        rP = [P.apply_async(w_sh, (['certpl_peak.py', *pr(E), *pr(d), '%s/peak%d.npz' % (out, i)],)) for i, (E, d) in enumerate(slab)]
        rN = P.apply_async(w_sh, (['certpl_near.py', *pr((LO+HI)/2), *pr((HI-LO)/2), str(float(AN)), 26],)); rC = P.apply_async(w_sh, (['certpl_peak.py', 15722852148, 10**10, 1, 10**9, '%s/ec.npz' % out],))
        rM = P.apply_async(w_sh, (['certpl_match.py', *pr((LO+HI)/2), *pr((HI-LO)/2), ':', *[x for E, d in slab for x in (*pr(E), *pr(d))], 15722852148, 10**10, 1, 10**9],))   # N, 띠, E_c 가 같은 고정점을 쓰는지
        res['far'] = [r.get() for r in rF]; res['peak'] = [r.get() for r in rP]; res['near'] = rN.get(); res['ec'] = rC.get(); res['match'] = rM.get(); say('[가지]', res['match']); ok &= '가지 확인 통과' in res['match']; D = rD.get(); S = rS.get()[0]
        for k in ('far', 'peak'): [say('['+k+']', x) for x in res[k]]
        say('[N]', res['near']); say('[E_c]', res['ec']); say('스칼라 (E_hi)', S, '| Delta<0 [1/10,37/50] 밖, 양 끝 E:', all(D), len(D)); g = lambda s, k: [float(x) for x in s.split(k+' [')[1].split(']')[0].split(',')]
        ok &= S and all(D) and res['near'].count('통과') == 1 and '실패' not in res['near'] and g(res['ec'], 'G*(아래 끝)')[1] < 0 < g(res['ec'], 'G*(위 끝)')[0] and all(g(x, 'dG*/dE')[0] > 0 for x in res['peak']+[res['ec']]); say('E_c 의 격리와 N:', ok)
        J = []
        for i in range(len(far)):
            for a, b, n in ((QA, Q1, 86), (Q2, QB, 40)): e = np.linspace(float(a), float(b), n+1); J += [(w_band, ('%s/far%d.npz' % (out, i), i, (e[j]+e[j+1])/2, np.nextafter((e[j+1]-e[j])/2*(1+1e-12)+1e-15, 1), 1_000_000)) for j in range(n)]
        nf = len(J)
        for i in range(len(slab)):
            q = g(res['peak'][i], 'q0 = q*(E)'); a, b = float(Q1)-q[1]-1e-7, float(Q2)-q[0]+1e-7; n = math.ceil((b-a)/4e-4); e = np.linspace(a, b, n+1); J += [(w_slab, ('%s/peak%d.npz' % (out, i), i, (e[j]+e[j+1])/2, np.nextafter((e[j+1]-e[j])/2*(1+1e-12)+1e-15, 1), 1_000_000, float(AN))) for j in range(n)]
        R = P.map(call, J, chunksize=1); F, L = R[:nf], R[nf:]
        for nm, X, pc in (('먼 부분', F, far), ('띠', L, slab)):
            for i, (E, d) in enumerate(pc): x = [r for r in X if r[0] == i]; bad = [r for r in x if not r[4]]; ok &= not bad; say('%s [%.8f, %.8f]: 띠 %d 상자 %d 최대 상계 %.2e %s' % (nm, E-d, E+d, len(x), sum(r[3] for r in x), max(r[5] for r in x), '통과' if not bad else '실패 %d: %s' % (len(bad), [(round(r[1], 5), r[3], np.round(r[6], 5).tolist()) for r in bad[:3]])))
    say('전체 %s, 상자 %d, %.0fs' % ('통과' if ok else '실패', sum(r[3] for r in R), time.time()-t0)); json.dump(dict(ok=bool(ok), hash=HS, lines=res, far=[[r[0], r[1], r[2], r[3], r[4], r[5]] for r in F], slab=[[r[0], r[1], r[2], r[3], r[4], r[5]] for r in L]), open(out+'/result.json', 'w'), ensure_ascii=False)
