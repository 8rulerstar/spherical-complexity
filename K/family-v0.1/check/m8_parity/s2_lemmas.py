"""s2: PARITY.md 의 중간 부등식을 무작위 점에서 시험. 식은 PARITY.md 본문에서 옮겨 적었고, L1 은 [E] 정의 (m8lib.L1_def) 로 계산한다.
사용: s2_lemmas.py seed.  무작위: a in {4,6,8}, b 홀수 (로그 고른 61..6001), rho in (.1,.9), eps 는 (T>0, n<1) 구간의 무작위 분율, sg 는 로그 고른."""
import sys, random, time
from m8lib import *
from mpmath import pi as PI
seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1
random.seed(seed); t0 = time.time()
W = {}   # name -> worst (max of lhs - rhs, should be <= 0) ; counts
def chk(name, val, tol=0):
    w, n, bad = W.get(name, (mpf('-inf'), 0, 0)); W[name] = (max(w, val), n + 1, bad + (val > tol))
sup7 = mpf('-inf'); sup7b = mpf('-inf'); nd = 0; skipped = 0
while time.time() - t0 < 42:
    a = random.choice([4, 6, 8]); b = int(exp(random.uniform(float(log(61)), float(log(6001))))) | 1; rho = mpf(random.uniform(.1, .9))
    r = find_eps(a, b, rho)
    if r is None: skipped += 1; continue
    eps = r[0] + (r[1] - r[0]) * mpf(random.random()); setdps(b, eps, extra=70); eps = +eps; xi = Xi(a, b, rho); p = 1 - eps; D = data(xi, p)
    if not (D['T'] > -mpf(10) ** -20 and D['n'] < 1 and D['t'] ** 2 * D['v'] < 1): skipped += 1; continue
    nd += 1; t, b0, h, la, v = D['t'], D['b0'], D['h'], D['la'], D['v']
    al = (1 - rho) / a; Hg = (p * la - a * h) / (b - a); Ha = h - Hg; u2 = Ha ** 2 / (al * p ** a); g2 = b * Hg ** 2 / (rho * p ** b)
    P = p ** (b - a); pi_ = rho * P / (1 - rho); V = (1 - rho) * (a - 1) * p ** (a - 2); w = V * t * t
    tp = Hg / (rho * p ** (b - 1)); em = p * b0 / (b * t); lam_a = a * Ha / p; lam0 = 1 / t + V * t; Ks = 1 / t - V * t
    chk('data: Hg = rho p^b (b0/b + t/p)', abs(Hg - rho * p ** b * (b0 / b + t / p)) - mpf(10) ** -40)
    chk("data: t' = t(1+em)", abs(tp - t * (1 + em)) - mpf(10) ** -40)
    chk('data: -Ha (>0 이어야)', -Ha); chk('data: pi - 1', pi_ - 1); chk('data: w - 1', w - 1)
    Phi = lambda K, tau: -log(V * t * t) / 2 + mpf(1) / 2 + V * t * t / 2 - log(1 + K / (V * tau)) / 2 - K * tau / 2 - (K - lam0) ** 2 / (4 * V)
    Bq = 2 * V * tp - lam0; Cq = V * (tp - t) * (V * tp - 1 / t); Kp = (-Bq + sqrt(Bq * Bq - 4 * Cq)) / 2; Mtp = Phi(Kp, tp)
    C1 = 4 * rho * a * u2 * P / (1 - rho) + 4 * Ha * Hg / (al * p ** a)
    ka0 = -log(1 + pi_) / 2 + (v - V) * t * t / 2 - g2 / 2
    chk('L5: ka0 <= rho(b-1)p^(b-2)t^2/2', ka0 - rho * (b - 1) * p ** (b - 2) * t * t / 2)
    chk('L5: lam_a - lam0 식', abs(lam_a - lam0 + rho * p ** (b - 2) * t + rho * p ** (b - 1) * b0) - mpf(10) ** -40)
    chk("L7: em <= (1-w)/4 (가정)", em - (1 - w) / 4)
    for _ in range(14):
        mode = random.random()
        if mode < .5: sg = P * mpf(10) ** random.uniform(-5, 5)
        else: sg = mpf(10) ** random.uniform(float(log(P) / log(10)) - 2, 0)
        if sg >= 1: sg = mpf(random.uniform(.01, .99))
        x = sqrt(1 - sg); xa = x ** a; xb = x ** b
        L = L1_def(xi, p, D, sg)
        # 명제 1 (2.4)
        vr = (x ** (a - 1) - pi_ * x ** (b - 1)) / (1 + pi_)
        m_a = a * x ** (a - 1) * Ha / (1 + xa); m_g = b * x ** (b - 1) * Hg / (1 - xb); m = m_g - m_a
        D2 = 1 - x ** (2 * a - 2) + (a - 1) * x ** (a - 2) * sg
        Wa = al * a * p ** a / 2 * D2 / (1 + xa); Wg = rho * p ** b / 2 * (1 + xb - (b - 1) * x ** (b - 2) * sg - b * x ** (2 * b - 2) * sg / (1 - xb)); Wt = Wa + Wg
        T1 = log(sg / (1 - vr ** 2)) / 2; T2 = u2 * xa / (1 + xa); T3 = -g2 * xb / (1 - xb); T4 = -sg * m * m / (2 * Wt)
        cf = T1 + T2 + T3 + T4
        chk('P1: |닫힌 꼴 - 정의| (상대)', abs(cf - L) / (1 + abs(L)) - mpf(10) ** -25)
        # 보조정리 2
        chk('L2a: vr in (0, x^(a-1)]', max(-vr, vr - x ** (a - 1)))
        chk('L2b: Wg >= 0', -Wg / (rho * p ** b) - mpf(10) ** -30); chk('L2b: Wg <= rho p^b', Wg - rho * p ** b); chk('L2b: Wg <= (3pi^2/16) rho b p^b sg', Wg - 3 * PI ** 2 / 16 * rho * b * p ** b * sg)
        chk('L2c: sg <= D2 <= 2(a-1)sg', max(sg - D2, D2 - 2 * (a - 1) * sg))
        chk('L2d: m_g 위아래', max(m_g - 2 * Hg / sg, 2 * Hg / sg * (1 - 2 * b * sg) - m_g) / (Hg / sg))
        chk('L2d: x^b/(1-x^b) 아래', (2 / (b * sg)) * (1 - 2 * b * sg) - xb / (1 - xb))
        chk('L2e: m_a 위아래', max(m_a - a * Ha / 2, a * Ha / 2 * (1 - (a - 1) * sg) - m_a))
        Qp = log(sg / (1 - x ** (2 * a - 2))) / 2 + u2 * (xa - x ** (2 * a - 2)) / D2
        chk('L2f: 항등식', abs(log(sg / (1 - x ** (2 * a - 2))) / 2 + u2 * xa / (1 + xa) - sg * m_a ** 2 / (2 * Wa) - Qp) - mpf(10) ** -30)
        # 보조정리 3
        chk('L3: L1 - Q - C1/sg', L - Qp - C1 / sg)
        # 보조정리 4
        if 2 * b * sg + 2 * pi_ <= mpf(1) / 2:
            K = 4 * Hg / (p * sg)
            Gh = -log(mpf(a - 1)) / 2 + u2 / 2 - log(1 + K / (V * tp)) / 2 - K * tp / 2 - (K - lam_a) ** 2 / (4 * V)
            dW = a * sg / 2 + 4 * rho * b * p ** (b - 2) / V; e_m = 8 * b * Hg / p + (a - 1) * sg * lam_a
            E4 = 4 * b * Hg * tp / p + 2 * b * sg + 2 * pi_ + (dW * (K - lam_a) ** 2 + 2 * e_m * abs(K - lam_a)) / (4 * V)
            chk('L4: L1 - Ghat - E4', L - Gh - E4)
            chk('L4(ii)', T3 - (-K * tp / 2 + 4 * b * Hg * tp / p))
            chk('L4(iii)', T1 - (-log(mpf(a - 1)) / 2 - log(1 + K / (V * tp)) / 2 + 2 * b * sg + 2 * pi_))
            chk('L4(iv)', T4 - (-(K - lam_a) ** 2 / (4 * V) + (dW * (K - lam_a) ** 2 + 2 * e_m * abs(K - lam_a)) / (4 * V)))
            chk('L4(iv): W <= (V p^2 sg/2)(1+dW)', Wt - V * p * p * sg / 2 * (1 + dW))
            chk('L5: 항등식', abs(Gh - Phi(K, tp) - ka0 - (lam_a - lam0) * (2 * K - lam0 - lam_a) / (4 * V)) / (1 + abs(Gh)) - mpf(10) ** -30)
            chk("L6: Phi(K,t') - M(t')", Phi(K, tp) - Mtp, tol=mpf(10) ** -30)
            sup7 = max(sup7, (L - Phi(K, tp)) / (b * P * (1 + K) ** 2)); sup7b = max(sup7b, (L - Mtp) / (b * P))
            chk("띠: L1 (정의) 자체", L)
    chk('L6: M(t(1+em)) + (49/3200)(1-w)^2 em^2', Mtp + mpf(49) / 3200 * (1 - w) ** 2 * em ** 2)
# 보조정리 6 단독: 무작위 (w, e, K)
mp.dps = 40
for _ in range(4000):
    w = mpf(random.uniform(.02, .98)); t = mpf(random.uniform(.3, 3)); V = w / t ** 2; lam0 = 1 / t + V * t
    Phi = lambda K, tau: -log(w) / 2 + mpf(1) / 2 + w / 2 - log(1 + K / (V * tau)) / 2 - K * tau / 2 - (K - lam0) ** 2 / (4 * V)
    chk('L6a: |Phi(K_*,t)|', abs(Phi(1 / t - V * t, t)) - mpf(10) ** -35)
    K = mpf(10) ** random.uniform(-3, 2) * lam0
    chk('L6a: Phi(K,t) <= 0', Phi(K, t), tol=mpf(10) ** -35)
    e = mpf(random.random()) * (1 - w) / 4; tau = t * (1 + e)
    Bq = 2 * V * tau - lam0; Cq = V * (tau - t) * (V * tau - 1 / t); Kp = (-Bq + sqrt(Bq * Bq - 4 * Cq)) / 2; M = Phi(Kp, tau)
    chk('L6b: Phi(K,tau) <= M(tau)', Phi(K, tau) - M, tol=mpf(10) ** -35)
    chk('L6d: M(t(1+e)) <= -(49/3200)(1-w)^2 e^2', M + mpf(49) / 3200 * (1 - w) ** 2 * e * e, tol=mpf(10) ** -35)
    chk('L6c: K_1 < K_+', (1 / tau - V * tau) - Kp, tol=mpf(10) ** -35)
print('seed', seed, '| 자료', nd, '건 (건너뜀', skipped, ') | sec', round(time.time() - t0, 1))
print('이름 | 시험 수 | 위반 수 | 최대 (좌변 - 우변, <= 0 이어야)')
for k, (w_, n_, bad) in W.items(): print(k, '|', n_, '|', bad, '|', mp.nstr(w_, 4))
print("띠 안 (보조정리 4 의 가정을 만족하는 점): sup (L1 - Phi(K,t'))/(b p^(b-a) (1+K)^2) =", mp.nstr(sup7, 5), "; sup (L1 - M(t'))/(b p^(b-a)) =", mp.nstr(sup7b, 5))
