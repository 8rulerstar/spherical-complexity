# 보조정리 K (b) 의 틈 K1, K2 와 보조정리 D1' 의 완전한 증명 (2026-12-31)

상태: AI 가 유도, 사람 검토 없음. 대상은 33-family/fp3/P3.md ([P3]) 6.3절의 [틈 K1], [틈 K2], 3절의 D1'.
기호는 [P3], lemDC/DC.md ([DC]), lemAR/AR.md ([AR]), 32-energy-exponent 원고 ([E]) 를 따른다.
수치 대조는 이 폴더의 스크립트 (`~/Projects/mdo/.venv/bin/python -W ignore 스크립트`, 각각 25초 이내). 자료는 (a, rho) = (3, .5), (5, .1), (8, .8), b = 40960, 655360, n = (T = 0 점) 과 .95 의 12벌 (R = 15 ~ 459).

---

## 0. 먼저 볼 것

**P3 의 결함.** 결론을 바꾸는 오류는 찾지 못했다. 사소한 것 넷:

- (P-1) lib3.py 의 `Wmaker(reduced=True)` 는 부피 항을 vol_ex 로 둔다. 본문 6.3 1단계는 "vol_ex 를 vol_red 로 바꾼 것" 이라 했으므로 코드와 글이 다르다. 차는 C e^(-.72 R) 이하 ((K.3.2)) 라 v4_out.txt 의 결론에는 영향이 없다.
- (P-2) D1' 의 (3.4) 에서 가정 "Y_n + n sigma >= 2 + c" 는 필요 없다. Th_1(Y_n + n sigma) 는 Phi_eps 와 Phi_0^(n) 에 똑같이 들어 있어 차에서 정확히 사라진다 (5절).
- (P-3) 6.3 2단계의 "n 으로 나뉘는 계수" 목록에 교차 계수 q_eta c_sigma/(n c_h^2) 가 빠져 있다. 이것도 O(omega) 다 (표 3 의 6행).
- (P-4) 6.3 3단계는 원판 |kappa| <= .3 을 쓰고 4단계는 (4.7) (실수 |kappa| <= 1/4 의 chi <= e^(-R/4.1)) 을 쓴다. 복소 kappa 에서는 |chi| 가 더 크다 (아래 Omega 에서 e^(-.222 R)).
  [P3] 는 4단계에 원판을 쓰지 않았으므로 오류는 아니다. 아래 증명은 W 전체를 복소 영역에서 다루므로 지수가 .222 로 바뀐다 (결론 e^(-R/5) 는 그대로 성립).

**결론 요약.**
- [틈 K2] 닫음. P_red, P_ex - P_red, eps_v 의 성분을 닫힌 식으로 적고 (표 1, 2), 값과 1, 2계 kappa 미분의 한계를 성분별로 줬다 (2절).
  [AR] (R.11) 의 꼴 ("미분 한 번에 C b/r^2 배") 은 맞고 여유가 있다: kappa 미분 한 번에 (2.1 R + 6) 배 이하.
- [틈 K1] 닫음. Mj_red 의 계수 16개의 표 (표 3) 와 복소 영역 Omega 에서의 고른 한계 (4절).
- 가장자리 문제: Mj - Mj_red 에 Theta 가 없다는 것을 항등식 (K.3.1) 로 확인했다 (3절).
- 실제 증명 (4절) 은 미분 한계를 쓰지 않는다. W - psi 가 Omega 에서 해석적이고 크기가 C omega 라는 것만 보이고, 미분은 코시 부등식으로 얻는다. 그래서 [AR] 보조정리 P2 와 (R.11) 은 이 자리에서 필요 없다.
- D1' 의 처음부터 끝까지의 증명은 5절. 틈 없음 ([P3] 보조정리 B 인용).
- U0 <= T 의 접점 근처 논법은 닫힌다 (6절). 남는 것은 이 문서 밖의 인용뿐이다: [E] 명제 3.2 와 (3.4), [P3] 보조정리 A0 와 B, [DC] 1절의 닫힌 꼴 (1.3). 이 셋은 여기서 다시 증명하지 않았다 (수치로는 간접 확인).
- 상수는 존재만 보였다 (C, R_0, eps_0 는 (a, rho) 에만 의존, 값은 명시하지 않음). 4절의 조건 (K.4.6) 은 엉성한 노름으로는 R 이 60 ~ 100 이상에서야 성립한다 (s4_out.txt).

---

## 1. 설정

범위 𝒜 = { eps <= eps_0, b >= b_0, n <= 1, T >= 0 } ([P3] 1절). 𝒜 에서 R = b eps >= R_0, b <= R^3, eps <= C omega (omega := 1/R), eps S <= C omega (S := 1/n^2) ([P3] (1.6), (2.1)).
아래에서 eps_0 <= 1/(100 a), b_0 >= max(100, 2a) 를 더 가정한다. C 는 (a, rho) 에만 의존하는 상수.

좌표 ([P3] 4절, lib3.py `pair_frames`): tau = (1, 0), z = (k, r), r = sqrt(p - k^2), e = (0, 1), x^ = (r, -k)/sqrt p.
범함수 X = (f(tau), tau.grad f(tau), d_e f(tau), f(z), d_x^ f(z)), 여섯째는 zeta = z.grad f(z) - a f(z).

    k = p + kappa eps,   nu = 1 - 2 kappa,   nu_eps = nu - eps (1 - kappa)^2,   r^2 = p - k^2 = eps nu_eps,   s = eps nu_eps/p.        (K.1.1)

**복소 영역.** Omega := { kappa 복소수 : dist(kappa, [-1/4, 1/4]) <= 1/40 }. r = sqrt(eps nu_eps) 는 주 가지 (Re nu_eps > 0). Omega 에서 (eps <= 1/100, R >= 1):

    |kappa| <= .275,   Re nu >= .45,   |nu_eps - nu| <= 1.63 eps,   |nu_eps| >= .43,   |p/nu_eps - 1/nu| <= .4 eps,   |s| <= 1.6 eps,       (K.1.2)
    |r| <= 1.26 sqrt(eps),   |r/k| <= 1.3 sqrt(eps),   |k| >= .98,                                                                         (K.1.3)
    c_h := (k/p)^a :  |c_h - 1| <= .3 a eps,   |(c_h - 1)/eps - a kappa| <= a^2 eps,                                                       (K.1.4)
    |chi^2| = |k^2/p|^b <= theta := e^(-.444 R),   |k|^b <= e^(-.722 R),   p^b <= e^(-R).                                                 (K.1.5)

증명. (K.1.2): |nu_eps - nu| = eps |1 - kappa|^2 <= 1.275^2 eps. p nu - nu_eps = eps ((1-kappa)^2 - nu) = eps kappa^2 이므로 |p/nu_eps - 1/nu| = eps |kappa|^2/|nu nu_eps| <= eps (.0757)/(.45 x .43).
(K.1.3): |r|^2 = eps |nu_eps| <= eps (1.55 + .02). |k| >= p - .275 eps.
(K.1.4): kappa_e := kappa eps/p, |kappa_e| <= .28 eps. |c_h - 1| <= e^(a |kappa_e|) - 1 <= 1.01 x .28 a eps (a eps <= 1/100). |(1 + kappa_e)^a - 1 - a kappa_e| <= (a |kappa_e|)^2 e^(a|kappa_e|)/2 <= .04 a^2 eps^2, |a kappa_e - a kappa eps| = a |kappa| eps^2/p <= .28 a eps^2.
(K.1.5): |k/p|^b <= (1 + .275 eps/p)^b <= e^(.278 R), p^b <= e^(-R) (log p <= -eps). 끝.

대조: s4_const.py (i). Omega 의 경계와 실수 축 표본 28점에서 (좌변/우변) 의 최대: .997, .957 (.43/|nu_eps|), .937, .969, .921, .117, .954, .988 (12벌 모두 1 이하).

---

## 2. [틈 K2]: 행렬의 성분과 미분 한계

### 2.1 표 1: P_red = P_a + P_g

N Cov 의 일반식: 범함수 c f(x) + w.grad f(x), c' f(y) + w'.grad f(y), q = x.y 에 대해
N Cov = c c' xi(q) + c xi'(q)(w'.x) + c' xi'(q)(w.y) + xi'(q)(w.w') + xi''(q)(w.y)(w'.x) ([E] 2절, identities.py `cov`).
내적: tau.z = k, z.z = p, e.z = r, e.tau = 0, x^.tau = r/sqrt p, x^.z = 0, x^.e = -k/sqrt p. 순수 부분 xi_a(q) = al q^a 를 넣으면 (대칭 행렬, 위쪽만):

| (i, j) | P_a 의 성분 | kappa 의존 |
|---|---|---|
| (1,1), (1,2), (2,2), (3,3) | al, al a, al a^2, al a | 없음 |
| (1,3), (2,3), (4,5) | 0 | 없음 |
| (4,4), (5,5) | al p^a, al a p^(a-1) | 없음 |
| (1,4) | al k^a | k |
| (2,4) | al a k^a | k |
| (3,4) | al a k^(a-1) r | k, r |
| (1,5) | al a k^(a-1) r/sqrt p | k, r |
| (2,5) | al a^2 k^(a-1) r/sqrt p | k, r |
| (3,5) | al a k^(a-2) (-k^2 + (a-1) r^2)/sqrt p | k, r^2 |

P_g (축소 모형에서 g 는 tau 에서만): (1,1) = rho/b, (1,2) = rho, (2,2) = rho b, (3,3) = rho, 나머지 0. kappa 에 무관.

한계: Omega 에서 P_a 의 모든 성분 <= 2 al a^2 (|k| <= 1.003, |r| <= .13). 실수 [-1/4, 1/4] 에서 P_red 의 kappa 미분은 P_a 에서만 오고 크기 sqrt(eps) (d_kappa k = eps, d_kappa r = -(k/nu_eps) r).
즉 [AR] (R.11) 의 Lam 은 kappa 미분에 대해 "0계: rho b + C, 1, 2계: C sqrt(eps)" 로 훨씬 작다.

**행렬식 (정확).** D_M(s) := sig_11(s)(rho + s sig_22(s)) - s sig_12(s)^2 ([DC] (1.2), (1.3) 의 분모) 로

    det P_red = (b - a)^2 (rho/b) (al p^a)(al a p^(a-1)) s^2 D_M(s).                                                                      (K.2.1)

증명 (실수 kappa). (E, y') = (F + G, a F + b G) (F = f_a(tau), G = g(tau)) 는 행렬식 b - a 의 선형 변환이므로 det 에 (b-a)^2 이 붙는다. 좌표 (G; F, D_tau, H_a, D_z) 에서 G 는 나머지와 독립, 분산 rho/b.
나머지 넷은 f_a 의 넷에 D_tau 의 g 몫 (분산 rho, 독립) 을 더한 것. (H_a, D_z) 의 공분산은 diag(al p^a, al a p^(a-1)), 그것을 조건으로 한 (F, D_tau) 의 공분산이 [DC] 1절의 Sig + diag(0, rho) = M,
det M = Sig_11 (Sig_22 + rho) - Sig_12^2 = s^2 D_M. 양변이 kappa 에 해석적이므로 Omega 에서도 성립한다. 끝.

**역행렬의 한계.** eps_0 가 작으면 |s| <= 1.6 eps_0 에서 |D_M(s) - rho v_a/2| <= rho v_a/4 (D_M 은 s 의 해석 함수, D_M(0) = rho v_a/2). 그러면 Omega 에서

    || P_red(kappa)^(-1) || <= C_P/eps^2,   C_P = C_P(a, rho).                                                                            (K.2.2)

증명. 수반 행렬의 성분은 4x4 소행렬식, 24개 항의 합이고 각 항은 서로 다른 행, 열의 성분 넷의 곱. 크기가 b 인 성분은 (2,2) 하나 (rho b + al a^2), 나머지는 2a 이하. 따라서 소행렬식 <= 24 (rho b + 2a)(2a)^3 <= 400 a^3 rho b (b_0 가 커서 rho b >= 2a 일 때).
(K.2.1), (K.1.2): |det| >= (b^2/4)(rho/b) al^2 a p^(2a-1) (.43 eps)^2 rho v_a/4 >= .0075 rho^2 (1-rho)^3 b eps^2. 성분 <= 5.3e4 a^3/(rho (1-rho)^3 eps^2). 끝.

대조: s1_table.py. 표 1 로 만든 P_red 와 lib3.py `pair_mats` 의 P_red: 상대 잔차 1e-65 ~ 1e-454. (K.2.1) 상대 잔차 1e-56 ~ 1e-443 (복소 점 포함). min |D_M|/(rho v_a/2) = .986 ~ 1.0.
max_Omega |P_red^(-1)| eps^2 = 9.9, 2.8, 7.1 ((3, .5), (5, .1), (8, .8). b, n 에 무관). |P_a|/(2 al a^2) = .5. P_a 의 1, 2계 미분/sqrt(eps) = 2.1 ~ 6.4, 4.2 ~ 12.7 (b 에 무관).

### 2.2 표 2: Del := P_ex - P_red 와 eps_v

gam := (g(tau), d_e g(tau), d_x^ g(z)). P_ex 는 g(z) 를 조건으로 한 공분산 ([AR] 보조정리 S), P_red 는 gam 의 공분산을 diag(rho/b, rho, 0) 로 바꾼 것. u := N Cov(gam, g(z)) = ((rho/b) k^b, rho k^(b-1) r, 0), N Var g(z) = (rho/b) p^b 이므로
조건부 공분산은 Cov(gam) - u u^T b/(rho p^b). 그리고 Cov(g(tau), d_x^ g(z)) = rho k^(b-1) r/sqrt p, Cov(d_e g(tau), d_x^ g(z)) = rho k^(b-1)(e.x^) + rho (b-1) k^(b-2)(e.z)(x^.tau), Var d_x^ g(z) = rho p^(b-1).
gam 은 X 에 J = [e_1 + b e_2, e_3, e_5] 로 들어간다 (g(tau) 는 값에 1, 지름 미분에 b). 따라서 Del = J Del_g J^T ([AR] (R.5) 와 같다), chi^2 = (k^2/p)^b:

| Del 의 (i, j) | 식 | Omega 에서 절댓값의 한계 |
|---|---|---|
| (1,1) | -(rho/b) chi^2 | (rho/b) theta |
| (1,2) | -rho chi^2 | rho theta |
| (2,2) | -rho b chi^2 | rho b theta |
| (1,3) | -rho chi^2 r/k | 1.3 rho sqrt(eps) theta |
| (2,3) | -rho b chi^2 r/k | 1.3 rho b sqrt(eps) theta |
| (3,3) | -rho b chi^2 r^2/k^2 | 1.7 rho R theta |
| (1,5) | rho k^(b-1) r/sqrt p | 1.3 rho sqrt(eps) e^(-.72 R) |
| (2,5) | rho b k^(b-1) r/sqrt p | 1.3 rho b sqrt(eps) e^(-.72 R) |
| (3,5) | rho k^(b-2) (-k^2 + (b-1) r^2)/sqrt p | rho (1.1 + 1.7 R) e^(-.72 R) |
| (5,5) | rho p^(b-1) | 1.02 rho e^(-R) |
| 넷째 행과 열, (1,4) 등 | 0 | 0 |

    eps_v = sd (k/p)^b (1, b, b r/k, 0, 0),   sd = sqrt(rho p^b/b):   |성분| <= sqrt(rho theta/b) x (1, b, 1.3 b sqrt(eps)).              (K.2.3)

한계의 증명: (K.1.3), (K.1.5) 를 넣는다. 예: (3,3): rho b |r/k|^2 theta <= 1.69 rho b eps theta. (3,5): |k|^(b-2) <= 1.05 |k|^b, (b-1)|r|^2 <= 1.59 R. |sd (k/p)^b|^2 = (rho/b)|chi^2|.
모든 성분이 2 rho b theta 이하이고 0 이 아닌 블록이 4x4 이므로

    || Del(kappa) || <= 8 rho b theta   (Omega).   실제 크기는 rho b chi^2 ((2,2) 성분). [AR] (R.6) 의 25 rho b^3 보다 작다.                 (K.2.4)

**미분 (실수 kappa 가 [-1/4, 1/4]).** 두 가지 한계.

(가) 코시: 각 성분은 Omega 에서 해석적이므로 |d_kappa^j (성분)| <= j! 40^j x (표의 한계), 즉 1계 40배, 2계 3200배.

(나) 직접 (더 좋다): 표의 각 성분은 상수 x k^m r^l (m <= 2b, l = 0, 1, 2) 꼴 단항식 한두 개다 (chi^2 = k^(2b) p^(-b)). d_kappa k = eps, d_kappa r = -(k/nu_eps) r 이므로

    d_kappa (k^m r^l) = k^m r^l (m eps/k - l k/nu_eps),   |m eps/k| <= 2.05 R,   |l k/nu_eps| <= 4.2   (k >= .98, nu_eps >= .48).
    d_kappa (m eps/k - l k/nu_eps) = -m eps^2/k^2 - l eps/nu_eps + l k nu_eps'/nu_eps^2,   절댓값 <= .021 R + 17.5.

따라서 단항식 M 마다 |d_kappa M| <= (2.05 R + 4.2)|M|, |d_kappa^2 M| <= [(2.05 R + 4.2)^2 + .021 R + 17.5]|M|, 둘 다 (2.1 R + 6)^j |M| 이하 (R >= 1). 표의 한계는 단항식 절댓값의 합에 대한 것이므로

    | d_kappa^j Del_(ij) | <= (2.1 R + 6)^j x (표 2 의 한계에서 theta 를 chi^2(kappa), e^(-.72R) 를 k^b 로 바꾼 것),   j = 1, 2.              (K.2.5)

[AR] (R.11) 과의 비교: d_k = d_kappa/eps 이므로 k 미분 한 번에 (2.1 b + 6/eps) 배. (R.11) 의 "C b/r^2 = C b/(eps nu_eps) 배" 안에 든다. (R.11) 은 참이다.
eps_v 도 같다 (단항식 k^b, k^(b-1) r).

대조: s1_table.py. 표 2 로 만든 Del 과 `pair_mats` 의 P_ex - P_red: 상대 잔차 1e-54 ~ 1e-245 (복소 점 포함). 표에 없는 0 아닌 성분: 없음. eps_v 잔차 1e-62 ~ 1e-448.
max_Omega |Del_ij|/(표의 한계) = .835 ~ .979, |eps_v|/한계 = .25 ~ .96 (모두 1 이하, 표가 팽팽하다).
실수 여섯 점의 중심 차분: (가) 미분/(코시 한계) = 6e-6 ~ .32 (j = 1), 3e-5 ~ .20 (j = 2). (나) 미분/((2.1 R + 5)^j x 한계) = .82 ~ .95, .68 ~ .90 (즉 (K.2.5) 가 실제 크기다).

---

## 3. 가장자리 mu = 2 sqrt V 의 문제가 생기지 않는다는 것

[AR] 2.6: Theta_V(mu) 와 Theta_(V_a)(mu) 의 mu 미분의 차는 가장자리에서 sqrt(b) p^(b/2) 까지 커지고 2계는 유계가 아니다. [P3] 의 W 가 이것을 피한다는 주장을 식으로 확인한다.

Mj ([P3] (6.1)) 와 Mj_red (Q 를 hg^2 + Q_red, vol_ex 를 vol_red 로 바꾼 것) 는 zeta = (y', H_a, hg) 의 이차 다항식이고, Theta 가 들어간 항은 둘에 똑같이
J(y) + J'(y)(y' - y), (1 + th)[Th_v(lambda) + t ((a H_a + b sd hg)/p - lambda)] (참 v, 참 lambda, 참 y 에서의 값과 접선. 변수는 일차로만) 이다. 따라서 [P3] (4.1), (4.2) 로 정확히

    Mj - Mj_red = -(1/2) N(zeta) + (vol_ex - vol_red),                                                                                    (K.3.1)
    N(zeta) := (d - hg eps_v)^T P_ex^(-1) (d - hg eps_v) - d^T P_red^(-1) d,   d = (E, y', 0, H_a, 0),
    vol_ex - vol_red = -(1/2) log[ 1 + e_1/(A_p - A_k^2) ],   e_1 = rho p^(b-1) - 2 rho A_k k^(b-1) - rho^2 k^(2b-2).

우변에 Theta 가 없다. 비교 대상은 행렬 P_ex^(-1), P_red^(-1), 벡터 eps_v, 로그 하나뿐이고 모두 kappa 에 해석적이다. 변수 l' (= 곱수 mu sqrt p) 은 Mj 에서 일차로만 나오므로 mu 가 가장자리에 있든 아래에 있든 (K.3.1) 은 같다.
가장자리 가정이 쓰이는 곳은 부등식 T(E, y', k, h', l', 0) - T <= Mj - T ([P3] (6.3)) 하나이고, 거기서는 참 v 에 대한 Th_v 의 오목성 (l' >= 2 sqrt(pv) 는 U0 의 제약) 만 쓴다. 주장은 맞다.

(4.1) 의 증명 (한 줄): (X, zeta) 의 6x6 공분산의 역이차형식은 블록 역행렬로 zeta^2/Sig_Z + (d~ - C zeta/Sig_Z)^T P_ex^(-1) (d~ - C zeta/Sig_Z), d~ 는 X 의 자료 (넷째가 h' = H_a + sd hg).
zeta = (b-a) sd hg, Sig_Z = (b-a)^2 sd^2, C/Sig_Z x zeta = hg (eps_v + sd e_4) 이므로 d~ - (...) = d - hg eps_v. 다항식 항등식이라 복소 kappa 에서도 성립한다.

    Omega 에서 |A_p - A_k^2| >= (1-rho) rho/2 (eps_0 가 작으면),   |e_1| <= 4.2 rho e^(-.72 R),   | vol_ex - vol_red | <= C e^(-.72 R).           (K.3.2)

대조: s2_coef.py (iv). 무작위 자료 (y' 는 y 의 0 ~ 2배, H_a 는 H_a° 의 -1 ~ 2배, 곱수가 가장자리 아래인 점 포함), 복소 kappa 포함: (K.3.1) 의 상대 잔차 1e-63 ~ 1e-115 (좌변은 6x6 행렬로 직접).
s4_const.py (iii): |vol_ex - vol_red|/e^(-.72R) = .09 ~ .91.

---

## 4. [틈 K1] 과 보조정리 K (b) 의 완전한 증명

**진술 (K (b)).** 𝒜 에서 (R_0 가 크면) W 는 Omega 의 안쪽으로 해석적으로 이어지고

    sup_Omega | W - psi | <= C omega,     따라서 || W - psi ||_(C^2[-1/4, 1/4]) <= 3200 C omega.                                           (K.4.1)

복소 kappa 에서 W(kappa) 는 이차 다항식 Mj - T 의 임계값 K + (1/2) c^T H^(-1) c (Mj - T = K + c^T zeta - (1/2) zeta^T H zeta) 로 정의한다. 실수 kappa 에서는 H 가 양의 정부호 ([P3] 6.1) 라 최대값과 같다.

### 4.1 단계 A: 계수 표 (표 3)

[P3] (6.4)-(6.7): hg 는 Mj_red 에서 분리된다 (hg 부분은 (1+th)(t b sd/p) hg - (1+th) hg^2/2, 임계값 M_hg := (1+th)(t b sd/p)^2/2, kappa 에 무관).
나머지를 dY := (y' - y)/sqrt B, s~ := c_sigma sig + c_h eta (sig = dY/n, eta = (H_a - H_a°)/eps) 로 쓰면 (eta = (s~ - c_sigma dY/n)/c_h 를 (6.4) 에 넣은 것)

    Mj_red - T - (hg 부분) = Pi(dY, s~; pi)
      := pi_1 + pi_2 dY + pi_3 s~ - pi_4 dY^2 - (pi_5 s~^2 - 2 pi_6 s~ dY + pi_7 dY^2) - (1/2) QQ(a_1, a_2),                              (K.4.2)
    a_1 = pi_8 (pi_9 - s~),   a_2 = pi_10 + pi_11 s~ - pi_12 dY,
    QQ = [ (rho + pi_13 pi_16) a_1^2 - 2 pi_13 pi_15 a_1 a_2 + pi_13 pi_14 a_2^2 ] / [ pi_14 (rho + pi_13 pi_16) - pi_13 pi_15^2 ].

Pi 는 (dY, s~, pi) 의 고정된 유리식이다. a2c := a k^(a-1) p^(1/2 - a), A := 1/2 - (1+w) kappa/w.

| i | pi_i (정확한 식) | kappa 의존 | 극한 pi_0i | Omega 에서 \|pi_i - pi_0i\| 의 한계 |
|---|---|---|---|---|
| 1 | K_W(kappa) = K_W(0) + vol_red(kappa) - vol_red(0) | nu_eps, A_k | (1/2) log nu + w/4 | \|K_W(0) - w/4\| + (.1 + .6 a (1-rho)/rho) eps |
| 2 | e_5/n = (l_sig - l_eta c_sigma/c_h)/n | c_h | 0 | C eps sqrt S |
| 3 | l_eta/c_h | c_h | -t_0 | C eps |
| 4 | q_sig = gamma_B/2 - 1/4 | 없음 | 1/4 | C/b |
| 5 | q_eta/c_h^2 | c_h | 0 | C eps |
| 6 | q_eta c_sigma/(n c_h^2) | c_h | 0 | C eps sqrt S |
| 7 | q_eta c_sigma^2/(n c_h)^2 | c_h | 0 | C eps S |
| 8 | p/nu_eps | nu_eps | 1/nu | .4 eps |
| 9 | Delta' = Delta_0 + H_g°/eps - H_a° (c_h - 1)/eps | c_h | v_a t_0 A | \|Delta_0 - v_a t_0/2\| + C eps + (지수적으로 작음) |
| 10 | a2c H_a° | k | a h_0 = (1+w)/t_0 | C eps |
| 11 | a2c eps/c_h | k, c_h | 0 | 1.1 a eps |
| 12 | a2c eps c_sigma/(n c_h) | k, c_h | 0 | C eps sqrt S |
| 13 | s = eps nu_eps/p | nu_eps | 0 | 1.6 eps |
| 14, 15, 16 | sig_11(s), sig_12(s), sig_22(s) | s | v_a/2, v_a, 2 v_a | C eps |

𝒜 에서 eps <= C omega, eps sqrt S = sqrt(eps) sqrt(eps S) <= C omega, eps S <= C omega 이므로

    sup_Omega | pi(kappa) - pi_0(kappa) | <= C omega.                                                                                     (K.4.3)

행별 증명. kappa 에 무관한 실수 사실은 [P3] 보조정리 B 에서 온다: l_sig = n^2 - gamma_B (n^2 + 1 - n eps_E) = -1 + O(1/b) + O(eps) ((2.5)), l_eta = -t_0 + O(eps) ((2.4) 와 [P3] (6.8) 의 계산), c_sigma = 1/t_0 + O(eps), q_eta <= C eps,
Delta_0 = v_a t_0/2 + O(omega) ((2.6)), H_a° = h_0 + O(eps) + (지수적으로 작음), |H_g°| <= C b p^b ([AR] (R.16)).
- 1행. Mj_red 의 기준점 값에서 kappa 에 의존하는 것은 vol_red 와 QQ 뿐이고 K_W 는 QQ/2 를 더한 것이므로 K_W(kappa) - K_W(0) = vol_red(kappa) - vol_red(0) (정확)
  = (1/2) log(nu_eps/(p nu)) + (1/2) log nu - (1/2) log[(1 - A_p (k/p)^(2a-2))/(1 - A_p)] (nu_eps(0) = p, A_k^2 = A_p^2 (k/p)^(2a-2)).
  nu_eps/(p nu) = 1 - eps kappa^2/(p nu), 절댓값의 차 <= .17 eps. 1 - A_p >= rho, |(k/p)^(2a-2) - 1| <= .57 a eps 이므로 셋째 로그의 인자는 1 과 .57 a eps (1-rho)/rho 이하로 다르다 (eps_0 <= rho/(2a) 면 로그는 그 두 배 이하).
  K_W(0) = w/4 + O(omega): [P3] K (a) 로 Mj(기준점, kappa = 0) - T = W(0) = 0 (정확). (K.3.1) 과 계수 한계 (K.4.7) (2절에만 기댄다. 순환 없음) 로 Mj_red(기준점) - Mj(기준점) 은 지수적으로 작고, hg 부분의 기준값도 그렇다 (hg°^2 <= C b p^b, th <= C/eps).
  따라서 K_W(0) = QQ_기준(kappa = 0)/2 + (지수적으로 작음). kappa = 0 에서 a_1 = Delta_0 + H_g°/eps, s = eps, QQ = a_1^2/sig_11(0) + O(eps) = (2/v_a)(v_a t_0/2)^2 + O(omega) = w/2 + O(omega). (D1' 을 쓰지 않는다.)
- 2 ~ 7, 11, 12행. (K.1.4) 로 |1/c_h - 1| <= .31 a eps. e_5(kappa) = (l_sig + 1) - (l_eta c_sigma + 1) + l_eta c_sigma (1 - 1/c_h) = O(eps). 나머지는 위 사실과 |a2c| <= 1.1 a.
- 8, 13행. (K.1.2). 14 ~ 16행: sig_ij 는 |s| < 1 에서 해석적 ([DC] (1.2)).
- 9행. Delta' = (E - g_0 - c_h H_a°)/eps = Delta_0 + (h - H_a°)/eps - H_a° (c_h - 1)/eps, h - H_a° = H_g°. (K.1.4) 로 |(c_h - 1)/eps - a kappa| <= a^2 eps. 극한: v_a t_0/2 - a h_0 kappa = v_a t_0 A (a h_0 = (1+w)/t_0, v_a t_0^2 = w).
- 10행. a2c = a (k/p)^(a-1) p^(-1/2) = a + O(eps). 끝.

대조: s2_coef.py. (i) (K.4.2) 와 행렬로 직접 만든 Mj_red (무작위 (dY, s~, hg), Omega 의 점 20개): 상대 잔차 1e-67 ~ 1e-453. 임계값의 차도 같다.
(ii) max_Omega |pi_i - pi_0i| x R (12벌에서의 범위. 모두 b 에 대해 유계):
K_W .15 ~ .94, e_5/n .01 ~ .51, l_eta/c_h .08 ~ .85, q_sig .001 ~ .02, pi_5 .001 ~ .54, pi_6 .008 ~ .67, pi_7 .04 ~ 1.0, p/nu_eps .001 ~ .12, Delta' .08 ~ .64, pi_10 .04 ~ 3.0, pi_11 .02 ~ 1.7, pi_12 .09 ~ 3.3, s .005 ~ .50, sig_11 .02 ~ .93, sig_12 .07 ~ 3.0, sig_22 .19 ~ 7.8.
s4_const.py: 1행의 kappa 부분/(.1 + .6 a (1-rho)/rho) eps = .30 ~ .39. K_W(0) - QQ_기준(0)/2 = -.033 (R = 15), -4.5e-6 (R = 23), 1e-14 (R = 48), 1e-192 (R = 459). (K_W(0) - w/4) R = -.21 ~ .79.

### 4.2 단계 B: W_red - psi

극한 계수에서 (pi_13 = 0 이라 QQ = a_1^2/pi_14)

    Pi(dY, s~; pi_0) = (1/2) log nu + w/4 - t_0 s~ - dY^2/4 - (w/nu^2) [A - s~/(v_a t_0)]^2,     H_0 = diag(1/2, 2/(nu^2 v_a)),                    (K.4.4)

임계값은 psi(kappa) ([P3] (6.9) 아래의 대수: z = s~/(v_a t_0), -w z - (w/nu^2)(A - z)^2 의 임계값 -w A + w nu^2/4). 이 대수는 복소 kappa 에서도 그대로다.
CV(pi) := Pi(., .; pi) 의 임계값은 pi 의 유리식이고 { 분모 pi_14 (rho + pi_13 pi_16) - pi_13 pi_15^2 != 0, det H(pi) != 0 } 에서 해석적이다.
조밀 집합 pi_0(Omega) 위에서 분모 = rho v_a/2, det H_0 = 1/(nu^2 v_a) >= 1/(2.41 v_a) (|nu| <= 1.55). 따라서 (a, rho) 에만 의존하는 rho_0, L 이 있어 |pi - pi_0(kappa)| <= rho_0 이면
CV 가 해석적이고 |CV(pi) - CV(pi_0(kappa))| <= L |pi - pi_0(kappa)|, || H(pi)^(-1) || <= L. (K.4.3) 과 합쳐 (C omega <= rho_0 이면)

    W_red(kappa) = CV(pi(kappa)) + M_hg 는 Omega 의 안쪽에서 해석적,   sup_Omega | W_red - psi | <= L C omega + M_hg,   M_hg <= C b^2 e^(-R).        (K.4.5)

[M_hg = (1+th) t^2 b^2 sd^2/(2 p^2), th <= C/eps <= C b, sd^2 = rho p^b/b.]

대조: s2_coef.py (iii). max_Omega |W_red - M_hg - psi| x R = .001 ~ .067 (R >= 23), .49 (R = 15). min_Omega |det H| nu^2 v_a = 1.006 ~ 1.085.
s4_const.py (ii): CV(pi_0(kappa)) - psi(kappa) 의 절댓값 <= 4e-52 (Omega 의 복소 점. lim0 의 u_a 정밀도).

### 4.3 단계 C: W - W_red

(K.2.2), (K.2.4): 조건

    8 rho b theta x C_P/eps^2 <= 1/2                                                                                                      (K.4.6)

아래에서 (R_0 가 크면 성립: b <= R^3, 1/eps <= b, theta = e^(-.444 R)) P_ex = P_red + Del 은 Omega 에서 가역이고 (노이만 급수)

    || P_ex^(-1) || <= 2 C_P/eps^2,     || P_ex^(-1) - P_red^(-1) || <= 2 (C_P/eps^2)^2 x 8 rho b theta.

N(zeta) = d^T (P_ex^(-1) - P_red^(-1)) d - 2 hg eps_v^T P_ex^(-1) d + hg^2 eps_v^T P_ex^(-1) eps_v 이고 (K.2.3) 으로 |eps_v| <= 2.2 sqrt(rho b theta) 이므로,
N 을 (E, y', H_a, hg) 의 이차형식으로 볼 때 계수는 모두

    mu_* := C b^5 theta^(1/2) <= C R^15 e^(-.222 R)                                                                                       (K.4.7)

이하다 (16 rho C_P^2 b theta/eps^4, 4.4 C_P sqrt(rho b theta)/eps^2, 9.7 C_P rho b theta/eps^2 의 최대).
기준점 zeta° = (y, H_a°, hg°) 둘레로 다시 전개한다 (|y| = sqrt(B) Y_n <= C sqrt(b log R), |H_a°| <= C, |hg°| <= C, |E| <= C). (K.3.1), (K.3.2) 로 Mj - Mj_red 의 계수 (상수, 일차, 이차) 는 C b^2 mu_* 이하.
Mj_red - T 의 zeta° 둘레 계수: 이차 부분 H_r = A_c^T H(pi) A_c (+) (1 + th), A_c := [[1/sqrt B, 0], [c_sigma/(n sqrt B), c_h/eps]] ((dY, s~) = A_c (y' - y, H_a - H_a°)).
A_c^(-1) = [[sqrt B, 0], [-eps c_sigma/(n c_h), eps/c_h]], || A_c^(-1) || <= C sqrt b. 따라서 || H_r^(-1) || <= C b L, 일차 계수 |c_r| <= C b (|pi_2|, |pi_3| + QQ 의 몫 <= C, || A_c || <= C b).
이차식의 임계값의 섭동: H = H_r + dH, c = c_r + dc, K = K_r + dK, |dH|, |dc|, |dK| <= m := C b^2 mu_*, m || H_r^(-1) || <= 1/2 이면 H 는 가역, || H^(-1) || <= 2 || H_r^(-1) || 이고

    | CV - CV_r | <= m + (1/2)[ (2 |c_r| + m) m x 2 || H_r^(-1) || + |c_r|^2 x 2 || H_r^(-1) ||^2 m ] <= C b^6 mu_*.

따라서 W 는 Omega 의 안쪽에서 해석적이고 (R_0 가 크면)

    sup_Omega | W - W_red | <= C R^C e^(-.222 R) <= e^(-R/5).                                                                             (K.4.8)

대조: s4_const.py (iii). ||P_ex^(-1) - P_red^(-1)|| eps^4/(b theta) <= 2.5e-10, N 의 계수/(b^5 theta^(1/2)) <= 2e-18 (한계가 아주 엉성하다).
(K.4.6) 의 좌변에 해당하는 max_Omega |Del| |P_red^(-1)| (성분 최대값의 곱): R = 15, 23, 48 에서 1e8, 9e5, 1e4 (5, .1), R = 59 에서 .3, R >= 92 에서 8e-6 이하. 즉 이 논법은 R 이 대략 60 ~ 100 이상에서야 시작된다.
s2_coef.py (iii): max_Omega |W - W_red|/e^(-.22 R) = .04 (R = 15), .004 (R = 23), 4e-5 (R = 48), 3e-12 (R = 115), 1e-46 (R = 459). 실제로는 R = 15 에서도 작다.

### 4.4 단계 D: 코시

(K.4.5), (K.4.8) 로 W - psi 는 Omega 의 안쪽에서 해석적이고 sup <= C omega (psi 는 Re nu > 0 에서 해석적). kappa_0 가 [-1/4, 1/4] 에 있으면 반지름 1/40 의 닫힌 원판이 Omega 에 들어 있으므로
|(W - psi)^(j)(kappa_0)| <= j! 40^j sup_Omega |W - psi|. j = 0, 1, 2 에서 (K.4.1). 끝.

대조: s2_coef.py (v). 실수 일곱 점에서 직접 차분: max |(W - psi)'| R = .03 ~ .54, max |(W - psi)''| R = .50 ~ 4.1 (R >= 23), 10.5 (R = 15). 코시 한계 (40배, 3200배) 안이고 b 에 대해 유계.

**쓰인 것.** [P3] 보조정리 A0, B (실수, kappa 에 무관한 전개), [P3] K (a) (W(0) = 0), [DC] (1.1)-(1.3) (Q_red 의 닫힌 꼴. 양변이 유리식이라 복소 kappa 로 이어진다), [AR] (R.16), 이 문서의 표 1 ~ 3. [AR] 보조정리 P2, N, (R.6), (R.10), (R.11) 은 쓰지 않았다.

---

## 5. 보조정리 D1' 의 완전한 증명 (축척 sigma = (Y' - Y_n)/n)

축소 쌍 지수 ([DC] 1절, dc_lib.py `Tred`): T_red(E, y', k, h', rho') = 1 + Th_B(y') + Th_V(mu) + vol_red - Q_red/2,
Q_red = g^2 b/rho + h'^2/(al p^a) + rho'^2/(al a p^(a-1)) + q4, g = (y' - aE)/(b-a), V = v_a p^(a-2), mu = a h'/p - k rho'/(sqrt(p) r), vol_red = (1/2) log[(p - k^2)/(A_p - A_k^2)], q4 = v^T M^(-1) v ((1.3)).

    k = p + kappa eps,   y' = sqrt(B)(Y_n + n sigma),   h' = h + eps eta,   rho' = sqrt(eps v_a) r_s,   Y_n = n + 1/n = y/sqrt B.                      (K.5.1)

(축척 변수 r 을 여기서는 r_s 라 쓴다. 1 ~ 4절의 r = sqrt(p - k^2) 와 구별.)

**보조정리 D1'.** c > 0 마다 C, eps_0 가 있어 𝒜 에서, |kappa| <= 1/2 - c, |sigma|, |eta|, |r_s| <= 1/c 이면 (Phi_eps := T_red - T, Phi_0^(n) 은 [P3] (3.3))

    | Phi_eps - Phi_0^(n) | <= C omega,                                                                                                   (K.5.2)

그리고 L_0 - r_s/sqrt(nu) >= 2 + c 인 부분에서는 (kappa, sigma, eta, r_s) 에 대한 1, 2계 편미분의 차도 C omega 이하다 (Y_n + n sigma 에 대한 가정은 필요 없다).

**증명.**

(i) 기하. p - k^2 = eps nu_eps ((K.1.1): p - k^2 = eps (p nu - kappa^2 eps), nu + kappa^2 = (1-kappa)^2). nu >= 2c 이고 eps_0 <= c/3 이면 nu_eps >= c. s = eps nu_eps/p <= 2 eps.
kp := k/p = 1 + kappa eps/p. (kp^a - 1)/eps = (kappa/p) sum_(j>=1) C(a,j) (kappa eps/p)^(j-1) 은 (kappa, eps) 의 다항식 (1/p 포함) 이다.

(ii) y' 쪽 (정확). eps_E := a E/sqrt B, gamma_B := b B/(rho (b-a)^2) 로 g^2 b/rho = gamma_B (Y_n + n sigma - eps_E)^2, Th_B(y') = Th_1(Y_n + n sigma) + (1/2) log B.

    -(1/2) g^2 b/rho = -(gamma_B/2)(Y_n - eps_E)^2 - gamma_B [ (1 + n^2 - n eps_E) sigma + n^2 sigma^2/2 ]     ((Y_n - eps_E) n = 1 + n^2 - n eps_E).

(iii) v_1 = E - g - m_1, m_1 = h' kp^a + rho' kp^(a-1) sqrt(s) ([DC] (1.1)). g = g_0 + n sqrt(B) sigma/(b-a) = g_0 + eps c_sigma sigma, sqrt(s) rho' = eps sqrt(nu_eps v_a/p) r_s. Delta_0 := (E - h)/eps - g_0/eps 로

    v_1/eps = Delta_0 - c_sigma sigma - h (kp^a - 1)/eps - kp^a eta - kp^(a-1) sqrt(nu_eps v_a/p) r_s   (정확),     a_1 := v_1/s = (v_1/eps) p/nu_eps.

(iv) a_2 := v_2/sqrt(s) = -m_2/sqrt(s) = a c_k^(a-1) p^(-a/2) (h + eps eta) + [(a-1) c_k^(a-2) s - c_k^a] sqrt(v_a p/nu_eps) p^(-(a-1)/2) r_s, c_k := k/sqrt p (정확. rho' p^(-(a-1)/2)/sqrt(s) = sqrt(v_a p/nu_eps) p^(-(a-1)/2) r_s).

(v) q4 = [ (rho + s sig_22) a_1^2 - 2 s sig_12 a_1 a_2 + s sig_11 a_2^2 ] / D_M(s) ([DC] (1.3)). eps_0 가 작으면 D_M >= rho v_a/4.

(vi) z 쪽: h'^2/(al p^a) = (h + eps eta)^2/(al p^a), rho'^2/(al a p^(a-1)) = eps (a-1) r_s^2 p^(1-a) (v_a/(al a) = a - 1).

(vii) 곱수: Th_V(mu) = Th_1(G) + (1/2) log v_a + ((a-2)/2) log p,   G := mu/sqrt V = [ a (h + eps eta)/p - c_k sqrt(v_a/nu_eps) r_s ] / sqrt(v_a p^(a-2)).

(viii) 로그: vol_red = (1/2) log eps + (1/2) log nu_eps - (1/2) log(A_p - A_k^2). A_p - A_k^2 >= (1-rho) rho p^(a-1) >= (1-rho) rho/2 (k^2 <= p).

(ix) 모으기 (정확). kappa, sigma, eta, r_s 에 무관한 것을

    C_T := 1 + Th_1(Y_n) + (1/2) log B - (gamma_B/2)(Y_n - eps_E)^2 + (1/2) log eps - T + (1/2) log[ v_a/((1-rho) rho) ]

에 모으면

    Phi_eps = [ Th_1(Y_n + n sigma) - Th_1(Y_n) ] + Th_1(G) + F,                                                                           (K.5.3)
    F := C_T - gamma_B [ (1 + n^2 - n eps_E) sigma + n^2 sigma^2/2 ] + (1/2) log nu_eps + ((a-2)/2) log p - (1/2) log[ (A_p - A_k^2)/((1-rho) rho) ]
         - (h + eps eta)^2/(2 al p^a) - eps (a-1) r_s^2 p^(1-a)/2 - q4/2.                                                                 (K.5.4)

F 와 G 는 변수 x = (kappa, sigma, eta, r_s) 와 계수 벡터

    c := (eps, n^2, gamma_B, n eps_E, c_sigma, Delta_0, h, C_T)

만의 함수다 ((i)-(viii) 에서 b, B, E, y 는 이 여덟을 통해서만 들어온다. p = 1 - eps, k, nu_eps, s, kp, c_k, A_p, A_k 는 (eps, kappa) 의 함수).
정의역 X_c := { |kappa| <= 1/2 - c, |sigma|, |eta|, |r_s| <= 1/c }, 계수 집합
𝒞 := { 0 <= eps <= eps_0, 0 <= n^2 <= 1, |gamma_B - 1| <= 1/2, |n eps_E| <= 1, |c_sigma - 1/t_0| <= 1, |Delta_0 - v_a t_0/2| <= 1, |h - h_0| <= 1, |C_T - C_T0| <= 1 } (볼록, 조밀).
X_c x 𝒞 의 근방에서 F, G 는 실해석적이다: 분모 nu_eps >= c, D_M >= rho v_a/4, A_p - A_k^2 >= (1-rho) rho/2, p >= 99/100 이 0 에서 떨어져 있고, 1/eps 는 (i) 의 다항식으로만 나타난다.
따라서 |alpha| <= 2 인 x 미분 d^alpha 에 대해 (선분 [c_0, c] 가 𝒞 안에 있으므로 평균값 정리)

    | d^alpha F(x; c) - d^alpha F(x; c_0) | + | d^alpha G(x; c) - d^alpha G(x; c_0) | <= C | c - c_0 |,                                    (K.5.5)
    c_0 := (0, n^2, 1, 0, 1/t_0, v_a t_0/2, h_0, C_T0),     C_T0 := 1/2 + w/4 + (1/2) log(a-1).

(x) 계수의 수렴: | c - c_0 | <= C omega. eps <= C omega. gamma_B - 1 = O(1/b), n eps_E = O(eps), c_sigma - 1/t_0 = O(eps) ([P3] (2.5)), Delta_0 - v_a t_0/2 = O(omega) ((2.6)), h - h_0 = O(eps).
C_T: Th_1(Y_n) = n^2/2 - log n (n <= 1), Y_n^2 = S + 2 + n^2 이므로 Th_1(Y_n) - Y_n^2/2 = -log n - S/2 - 1. (1/2) log B + (1/2) log eps = (1/2) log R + (1/2) log(rho (1 + eps_B)).
(gamma_B/2)(Y_n - eps_E)^2 - Y_n^2/2 = (gamma_B - 1) Y_n^2/2 - gamma_B (n eps_E)(S + 1) + gamma_B (n eps_E)^2 S/2 = O(S/b) + O(eps (S + 1)) = O(omega).
[P3] (2.2): T = (1/2) log R - log n - S/2 - 1/2 - w/4 + O(omega). 넣으면 (1/2) log R, log n, S/2 가 정확히 상쇄되고
C_T = 1 - 1 + 1/2 + w/4 + (1/2) log rho + (1/2) log[v_a/((1-rho) rho)] + O(omega) = C_T0 + O(omega).

(xi) 극한의 꼴. c = c_0 (eps = 0: p = 1, k = 1, nu_eps = nu, s = 0, kp = 1, (kp^a - 1)/eps = a kappa) 에서
v_1/eps = v_a t_0/2 - sigma/t_0 - a h_0 kappa - eta - sqrt(v_a nu) r_s = v_a t_0 [대괄호], [대괄호] := 1/2 - sigma/w - (1+w) kappa/w - r_s sqrt(nu/w) - eta/(v_a t_0)   (a h_0 = (1+w)/t_0, v_a t_0^2 = w),
q4/2 = a_1^2/(2 sig_11(0)) = (v_1/eps)^2/(v_a nu^2) = (w/nu^2) [대괄호]^2,   G_0 = a h_0/sqrt(v_a) - r_s/sqrt(nu) = L_0 - r_s/sqrt(nu),

    F(x; c_0) = C_T0 - (1 + n^2) sigma - n^2 sigma^2/2 + (1/2) log nu - h_0^2/(2 al) - (w/nu^2) [대괄호]^2.

a h_0^2/(1-rho) = (1+w)^2/(a u_a) = 1 + w - log u_a ([DC] (2.1)), Th_1(L_0) = w/2 - (1/2) log w, w = u_a (a-1) 이므로 C_T0 - h_0^2/(2 al) = w/4 - Th_1(L_0).
g(Y) = Th_1(Y) - Y^2/2 로 g(Y_n + n sigma) - g(Y_n) = [Th_1(Y_n + n sigma) - Th_1(Y_n)] - (1 + n^2) sigma - n^2 sigma^2/2. 따라서 정확히

    [ Th_1(Y_n + n sigma) - Th_1(Y_n) ] + Th_1(G_0) + F(x; c_0) = Phi_0^(n).                                                               (K.5.6)

(xii) 결론. (K.5.3), (K.5.6) 을 빼면 Th_1(Y_n + n sigma) - Th_1(Y_n) 이 정확히 사라지고

    Phi_eps - Phi_0^(n) = [ Th_1(G) - Th_1(G_0) ] + [ F(x; c) - F(x; c_0) ].

값: |Th_1'| <= 1 (모든 실수에서. |x| <= 2 면 |x|/2, 밖에서는 (|x| - sqrt(x^2 - 4))/2) 이므로 |Th_1(G) - Th_1(G_0)| <= |G - G_0| <= C omega. (K.5.5), (x) 로 (K.5.2).
미분: G_0 >= 2 + c 이고 |G - G_0| <= C omega <= c/2 이면 G, G_0 는 [2 + c/2, M] 에 있고 Th_1 은 거기서 C^3, 미분이 유계. 연쇄 법칙과 (K.5.5) 로 d^alpha [Th_1(G) - Th_1(G_0)] <= C omega. 끝.

n -> 0 에서의 고름: n 은 c 의 둘째 성분 n^2 (구간 [0, 1]) 으로만 F 에 들어오고, 발산하는 S, log n 은 C_T 안에서 T 와 정확히 상쇄된다 ((x)). (K.5.3) 의 첫 대괄호는 차에서 사라진다. 그래서 C 가 n 에 무관하다.

기대는 것: [P3] 보조정리 B ((2.2), (2.5), (2.6), h - h_0 = O(eps)), [DC] (1.1)-(1.3), [DC] (2.1).

대조: s3_D1.py. (i) (K.5.3) 의 상대 잔차 (F, G 를 계수 벡터 c 만으로 계산한 것과 dc_lib 의 T_red - T. 무작위 10점 + 고정 4점): 1e-70 ~ 1e-456. (K.5.6) 잔차 <= 6e-50.
(ii) |c - c_0| x R: eps .004 ~ .33, gamma_B .002 ~ .04, n eps_E .25 ~ 1.6, c_sigma .18 ~ 1.9, Delta_0 .05 ~ .62, h .007 ~ .33, C_T .17 ~ 1.1 (유계).
(iii) max |Phi_eps - Phi_0^(n)| x R = 5.5 ~ 47 (|kappa| <= .4, |sigma| <= 2, |eta| <= 3, |r_s| <= .5. 가장자리 근처 포함).
(iv) 고정 네 점 (G_0 >= 2.2) 에서 1계, 2계 편미분 (교차 포함) 의 차 x R: n = .95 에서 (33, 380), (181 ~ 186, 3100 ~ 3200), (455 ~ 459, 7900 ~ 8000) 으로 b = 40960 과 655360 에서 같다 (유계).
상수가 큰 것은 a = 3 에서 L_0 = 2.029 로 가장자리가 가깝기 때문이다 (Th_1'' 이 1/sqrt(G - 2) 로 커진다).

---

## 6. 결론: U0 <= T 의 접점 근처 논법

**닫힌다.** 사슬:

1. [P3] (6.3): U0 의 제약 집합에서 T(E, y', k, h', l', 0) - T <= W(kappa), kappa = (k - p)/eps 가 [-kappa_a, 1/5] (접선 부등식 둘과 th >= 0. 3절에서 다시 확인).
2. [P3] K (a): W(0) = W'(0) = 0 (정확. [E] 명제 3.2, (3.4)).
3. (K.4.1): || W - psi ||_(C^2[-1/4, 1/4]) <= C omega.
4. [P3] 6.4: kappa_0 = (sqrt(2/(1+w)) - 1)/2 < .21. kappa >= -kappa_0 에서 (1 - 2 kappa)^2 <= 2/(1+w) 이므로 psi'' = -2/(1 - 2kappa)^2 + 2w <= -(1-w).
   C omega <= (1-w)/2 이면 [-kappa_0, 1/5] 에서 W'' <= -(1-w)/2, 2 와 합쳐 W <= -(1-w) kappa^2/4 <= 0.
   kappa_0 < kappa_a 이면 [-kappa_a, -kappa_0] 에서 W <= psi + C omega <= psi(-kappa_0) + C omega < 0 (psi 는 [-kappa_a, 0] 에서 증가, [P3] (5.8)).
5. 따라서 U0 - T <= sup_[-kappa_a, 1/5] W <= 0.

이 가운데 [틈 K1], [틈 K2] 가 있던 3 은 4절로 닫혔다. 4절은 미분 한계 ([AR] (R.11), [틈 R2]) 를 쓰지 않으므로 U0 에 관해서는 [틈 R2] 도 필요 없다 (참고로 쌍에 대해서는 (K.2.5) 로 닫혔다. 삼중점과 L1 의 (R.11) 은 여기서 다루지 않았다).

**남는 것 (이 문서 밖의 인용. 새 틈은 아니다).**
- [E] 명제 3.2 와 (3.4) (K (a) 의 근거). 다시 증명하지 않았다. 수치: W(0) = 0 ~ 1e-67, 최대점과 기준 자료의 상대 차 <= 1e-70, W'(0) = -1.3e-20 (차분 폭 1e-10 의 3계 항) (s4_const.py (iv)).
- [P3] 보조정리 A0, B. 다시 증명하지 않았다. B 의 결과는 표 3 과 s3 (ii) 의 "x R 유계" 로 간접 확인.
- [DC] 1절의 닫힌 꼴 (1.3). 다시 유도하지 않았다. 수치 잔차 1e-67 이하 (s2 (i)).
- 상수가 명시적이지 않다: 4.2 의 L, rho_0 (조밀성), 2.1 의 eps_0 (D_M). R_0 는 (K.4.6) 때문에 엉성한 노름으로 60 ~ 100 이상. 정리가 "충분히 큰 b" 의 말이라 논리에는 지장이 없다.

**수치로 본 결론 (s2, s4).** 12벌 모두 W(0) = 0, max_Omega |W - psi| R 은 약 .5 이하 (W_red - psi 와 W - W_red 의 합), 실수 축 |(W - psi)''| R <= 10.5. 반례 없음.

---

## 7. 파일 (모두 gapK/)

- K.md: 이 문서.
- klib.py: 공통. 표 1, 2 의 닫힌 식 (`closed`), 표 3 의 계수 (`pivec`, `pivec0`), Pi (`Pi`, `cvPi`), 행렬로 만든 Mj 의 이차식 (`quad`. 복소 kappa, 축소판은 vol_red 사용), Omega 의 표본 (`omega_pts`). fp3/lib3.py 를 읽기 전용으로 불러 쓴다.
- s1_table.py, s1_out.txt: 2절 (표 1, 2, (K.2.1)-(K.2.5)).
- s2_coef.py, s2_out.txt: 3절 (K.3.1), 4절 (표 3, (K.4.2)-(K.4.8), (K.4.1)).
- s3_D1.py, s3_out.txt: 5절 ((K.5.2)-(K.5.6)).
- s4_const.py, s4_out.txt: 1절 ((K.1.2)-(K.1.5)), (K.3.2), 4.1 의 1행, 4.3 의 크기, K (a).
