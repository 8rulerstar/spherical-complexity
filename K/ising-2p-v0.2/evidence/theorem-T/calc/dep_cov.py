# T-DEPS.md 4절 [계산] 검산: (G) 판의 정확한 공분산 구조 (Lemma 0(b) 의 B1, B2)
# 유한 N 에서 모든 장을 독립 표준 가우스 좌표의 선형식으로 만들고 공분산 M M^T 를 정확히(부동소수) 비교한다.
# 실행: OMP_NUM_THREADS=1 python3 -B calc/dep_cov.py > logs/dep_cov.log
import itertools, math
import numpy as np

def build(N, p, c, eps, goe):
    """좌표: hollow A 의 g_ij (i<j), (goe 이면) Delta_ii, J_I (|I|=p).
    반환: 성분별 (h(1), h(eps), H(1), H(eps)) 의 계수 행렬 dict."""
    pairs = list(itertools.combinations(range(N), 2))
    trip = list(itertools.combinations(range(N), p))
    n2 = len(pairs) + (N if goe else 0)
    np_ = len(trip)
    nc = n2 + np_
    out = {}
    for k in (2, p):
        hx = np.zeros((N, nc)); hy = np.zeros((N, nc)); Ex = np.zeros(nc); Ey = np.zeros(nc)
        for x, h, E in ((np.ones(N), hx, Ex), (eps, hy, Ey)):
            if k == 2:
                # H_2 = sqrt(c) x^T A x / 2, A_ij = g_ij/sqrt(N) (i<j), A_ii = Delta_ii (goe), Var Delta_ii = 2/N
                for col, (i, j) in enumerate(pairs):
                    a = math.sqrt(c) / math.sqrt(N)
                    E[col] += a * x[i] * x[j]
                    h[i, col] += a * x[i] * x[j]   # h_i = sqrt(c) x_i (A x)_i
                    h[j, col] += a * x[i] * x[j]
                if goe:
                    for i in range(N):
                        col = len(pairs) + i
                        a = math.sqrt(c) * math.sqrt(2.0 / N)
                        E[col] += a / 2.0          # sqrt(c) A_ii x_i^2 / 2
                        h[i, col] += a             # h~_i = h_i + sqrt(c) Delta_ii
            else:
                beta = math.sqrt(math.factorial(p) * (1 - c) / 2.0)
                for t, I in enumerate(trip):
                    col = n2 + t
                    a = beta * N ** (-(p - 1) / 2.0)
                    xi = np.prod(x[list(I)])
                    E[col] += a * xi
                    for i in I:
                        h[i, col] += a * xi
        out[k] = (hx, hy, Ex, Ey)
    return out

def report(name, val):
    print(f"{name:70s} {val:.3e}")

def run(N, p, c, mminus):
    eps = np.ones(N); eps[:mminus] = -1.0
    print(f"--- N={N} p={p} c={c} m_-={mminus} ---")
    H = build(N, p, c, eps, goe=False)
    G = build(N, p, c, eps, goe=True)
    one = np.ones(N); P = np.eye(N) - np.outer(one, one) / N
    # (B1) 단일 배치
    h2 = G[2][0]; hp = G[p][0]
    report("max|Cov(h~^(2)) - c(I+11^T/N)|", np.abs(h2 @ h2.T - c * (np.eye(N) + np.outer(one, one) / N)).max())
    report("|Var(H~_2) - cN/2|", abs(G[2][2] @ G[2][2] - c * N / 2))
    report("max|1^T h~^(2) - 2 H~_2| (선형식 계수)", np.abs(one @ h2 - 2 * G[2][2]).max())
    report("max|1^T h^(p) - p H_p|", np.abs(one @ hp - p * G[p][2]).max())
    ht = h2 + hp
    S = one @ ht
    report("max|Cov(P h~, 1^T h~)|", np.abs(P @ ht @ S).max())
    apN = (1 - c) * math.factorial(p) / 2 * N ** (-(p - 1)) * math.comb(N - 2, p - 1)
    report("max|Cov(P h~) - (c + a_pN) P|", np.abs(P @ ht @ ht.T @ P - (c + apN) * P).max())
    report("max|Cov(P h~^(2)) - c P|", np.abs(P @ h2 @ h2.T @ P - c * P).max())
    report("max|Cov(P h~^(2), H~_2, H_p)| (성분별 독립)", max(np.abs(P @ h2 @ G[2][2]).max(), np.abs(P @ hp @ G[p][2]).max()))
    # (B2) 쌍 구조, 성분별
    blocks = [np.where(eps < 0)[0], np.where(eps > 0)[0]]   # rho = -, +
    Ub = np.zeros((2 * N, 4))
    for b, B in enumerate(blocks):
        Ub[B, b] = 1.0; Ub[N + B, 2 + b] = 1.0
    Pb = np.eye(2 * N) - Ub @ np.linalg.pinv(Ub)            # 블록마다, 장 종류마다 평균 빼기
    for k in (2, p):
        wH = np.vstack([H[k][0], H[k][1]]); wG = np.vstack([G[k][0], G[k][1]])
        CH = wH @ wH.T; CG = wG @ wG.T
        extra = np.zeros((2 * N, 2 * N))
        if k == 2:
            for i in range(N):
                for a in (i, N + i):
                    for b2 in (i, N + i):
                        extra[a, b2] = 2 * c / N
        report(f"k={k}: max|Cov_G(w) - Cov_H(w) - (2c/N) I(x)11^T|", np.abs(CG - CH - extra).max())
        report(f"k={k}: max|Cov_G(P w, U^T w)|", np.abs(Pb @ CG @ Ub).max())
        # 블록 안 공분산이 (I - 11^T/m) (x) C~_rho 꼴인지
        PCP = Pb @ CG @ Pb
        err = 0.0
        for b, B in enumerate(blocks):
            m = len(B)
            idx = np.concatenate([B, N + B])
            # C~ 추출: 대각 (i,i),(i,N+i),(N+i,N+i)
            i0 = B[0]
            Ct = np.array([[CG[i0, i0], CG[i0, N + i0]], [CG[N + i0, i0], CG[N + i0, N + i0]]])
            Ct = Ct - np.array([[CG[B[0], B[1]], CG[B[0], N + B[1]]], [CG[N + B[0], B[1]], CG[N + B[0], N + B[1]]]]) if m >= 2 else Ct
            Cent = np.eye(m) - np.ones((m, m)) / m
            target = np.kron(Ct, Cent)   # (h 블록, h' 블록) 순서와 맞춤
            err = max(err, np.abs(PCP[np.ix_(idx, idx)] - target).max())
            # 블록 사이 0
            other = blocks[1 - b]; idx2 = np.concatenate([other, N + other])
            err = max(err, np.abs(PCP[np.ix_(idx, idx2)]).max())
        report(f"k={k}: max|P Cov_G P - (+)_rho (I-11^T/m)(x)C~_rho|", err)
        # Euler: 에너지가 블록 합의 함수
        Ex, Ey = G[k][2], G[k][3]
        report(f"k={k}: max|H~_k(1) - (S_h+ + S_h-)/k|, |H~_k(eps) - ...|",
               max(np.abs(one @ G[k][0] - k * Ex).max(), np.abs(one @ G[k][1] - k * Ey).max()))
    # Gamma~_N - Gamma_N : 6차원 x = (T_{h,-},T_{h,+},T_{h',-},T_{h',+},E,E')/N 의 N^{-1}Cov
    def gam(M):
        rows = []
        tot = {k: None for k in (2, p)}
        hx = M[2][0] + M[p][0]; hy = M[2][1] + M[p][1]
        for B in blocks:
            rows.append(hx[B].sum(0))
        for B in blocks:
            rows.append(hy[B].sum(0))
        rows.append(M[2][2] + M[p][2]); rows.append(M[2][3] + M[p][3])
        R = np.array(rows)
        return R @ R.T / N
    gH, gG = gam(H), gam(G)
    d = gG - gH
    report("lambda_min(Gamma~_N - Gamma_N) (>= 0 이어야)", np.linalg.eigvalsh(d).min())
    report("max|Gamma~_N - Gamma_N| * N (O(1) 이어야)", np.abs(d).max() * N)
    report("lambda_min(Gamma_N) hollow", np.linalg.eigvalsh(gH).min())

if __name__ == "__main__":
    run(8, 3, 0.6, 3)
    run(9, 4, 0.9, 4)
    run(10, 3, 0.9, 2)
