# modelB/mk.py 가 ../certpl_match.py 에서 만든 사본. 직접 고치지 말 것
"""N 인증(전 구간 가지, 게이지 lam_2 = a)과 띠 조각(게이지 lam_2 = b)이 같은 고정점을 쓰는지의 구간 확인.
게이지 변환 lam_k -> lam_k + eps k, s -> s - eps v 는 G 와 R_pl 을 바꾸지 않는다(오일러 관계 <v, grad F_k(v)> = k F_k(v)). 겹침: rho0 -> rho0 - eps, sig0 -> sig0 - 2 eps rho0 + eps^2, rho -> rho - eps r, sig -> sig - 2 eps rho + eps^2 r, tau -> tau - eps q.
조각마다 가운데 E 에서, 변환한 띠의 X* 와 N 의 X* 가 모두 |I - Y H| < 1 인 상자(정류점이 많아야 하나) 안에 있음을 보인다. 두 가지는 조각 전체에서 연속이고 비퇴화이므로 한 점에서 같으면 조각 전체에서 같다.
사용: certpl_match.py dump E0분자 분모 d분자 분모 E...  |  certpl_match.py N분자 분모 분자 분모 : 조각들(각 4개)"""
import sys, subprocess
from fractions import Fraction as Fr
def dump(e0, d, Es):
    import certpl_peak as P; from certpl_E import iv, Q, lo, hi; import mpmath as mp
    o = P.peak(e0, d); print(float(o['lam2']).hex())
    for E in Es:
        e = Q(E.numerator, E.denominator)-Q(*e0)
        for x in o['X9']:
            v = iv.mpf(0)
            for a in x.c[::-1]: v = v*e+a
            v = v+x.R; print(mp.nstr(lo(v), 45), mp.nstr(hi(v), 45))
def run(a): r = subprocess.run([sys.executable, '-W', 'ignore', 'certpl_match.py', 'dump', *map(str, a)], capture_output=True, text=True); assert r.returncode == 0, r.stderr[-300:]; return r.stdout.split('\n')
if __name__ == '__main__':
    if sys.argv[1] == 'dump': a = list(map(int, sys.argv[2:6])); dump(a[:2], a[2:], [Fr(x) for x in sys.argv[6:]]); sys.exit()
    from concurrent.futures import ThreadPoolExecutor
    import certpl_peak as P, mpmath as mp; from certpl_E import iv, Q, lo, hi, mid, model
    i = sys.argv.index(':'); N = list(map(int, sys.argv[1:i])); r = list(map(int, sys.argv[i+1:])); pc = [r[j:j+4] for j in range(0, len(r), 4)]; Es = [Fr(p[0], p[1]) for p in pc]; pad = iv.mpf([-1, 1])*mp.mpf(10)**-40
    with ThreadPoolExecutor(5) as T: out = list(T.map(run, [N+Es]+[p+[E] for p, E in zip(pc, Es)]))
    rd = lambda L: [iv.mpf([mp.mpf(s) for s in l.split()])+pad for l in L]; la = iv.mpf(float.fromhex(out[0][0])); ok = True; RAD = mp.mpf(10)**-7
    for j, E in enumerate(Es):
        A = rd(out[0][1+9*j:10+9*j]); B = rd(out[1+j][1:10]); ep = (la-iv.mpf(float.fromhex(out[1+j][0])))/2; l3, l8, r0, s0, rh, sg, ta, r, q = B
        B = [l3+3*ep, l8+P.C.K3*ep, r0-ep, s0-2*ep*r0+ep*ep, rh-ep*r, sg-2*ep*rh+ep*ep*r, ta-ep*q, r, q]; c = [mp.mpf(mid(x)) for x in A]; X = [iv.mpf(x)+iv.mpf([-1, 1])*RAD for x in c]; M = model(Q(E.numerator, E.denominator))
        H = P.g9(X, M, la).h; Hm = mp.matrix(9, 9); H0 = P.g9([iv.mpf(x) for x in c], M, la).h
        for a in range(9):
            for b in range(9): Hm[a, b] = mid(H0[a][b])
        Y = Hm**-1; n = max(sum(max(abs(lo(v)), abs(hi(v))) for v in [iv.mpf(int(a == b))-sum((iv.mpf(Y[a, k])*H[k][b] for k in range(9)), iv.mpf(0)) for b in range(9)]) for a in range(9))
        ins = lambda Z: all(lo(x) < lo(z) and hi(z) < hi(x) for x, z in zip(X, Z)); dif = max(max(abs(lo(a-b)), abs(hi(a-b))) for a, b in zip(A, B)); g = n < 1 and ins(A) and ins(B); ok &= g
        print('조각 %d: 게이지 차 %s, |I-YH| <= %s (반경 1e-7), 두 해의 차 <= %s %s' % (j, mp.nstr(mid(ep), 3), mp.nstr(n, 3), mp.nstr(dif, 3), '같음' if g else '불일치'))
    print('가지 확인', '통과' if ok else '실패')
