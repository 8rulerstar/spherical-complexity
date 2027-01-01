# 보조정리 A 의 완전한 증명과 보조정리 R (i) 의 증명 (2026-12-31)

상태: AI 가 유도, 사람 검토 없음. 식마다 수치 대조 스크립트를 적었다 (이 폴더. 실행은 `~/Projects/mdo/.venv/bin/python -W ignore 스크립트`, a1 은 약 35초, 나머지는 각각 5초 이내).
기호는 33-family/proof.md 와 32-energy-exponent 원고 ([E]) 를 따른다. 남은 틈과 proof.md 에서 고쳐야 할 문장은 3절에 모았다.
수치 계산의 자료는 e1check/common.py 의 `data` (u 를 작업 정밀도까지 푼 것) 를 썼다.

## 0. 기호

a >= 3, 0 < rho < 1 고정. al = (1-rho)/a, v_a = (1-rho)(a-1). xi(q) = al q^a + (rho/b) q^b, p = 1 - eps, x = eps sqrt(b), R = b eps = x^2/eps.
U := [0, eps_0] x [x_-, x_+], 0 < x_- < x_+ < 무한대. "매끄럽다" 는 U 위에서 C^무한대 (eps = 0 포함) 라는 뜻이다.
f = f_a + g, f_a 와 g 는 독립, N Cov 가 al (x.y)^a, (rho/b)(x.y)^b.
A_q := (1-rho) q^{a-1} (= xi_a'(q)), V_a := v_a p^{a-2} (= xi_a''(p)), chi^2 := (k^2/p)^b (쌍에서 g(tau) 와 g(z) 의 상관계수의 제곱).

---

## 1. 보조정리 A

### 1.1 납작한 함수

**정의.** U 위의 함수가 납작하다는 것은 매끄럽고 eps = 0 에서 모든 편미분이 0 이라는 뜻이다. 납작한 함수의 모임을 F0 라 쓴다.

**(A.1)** 정수 i, j >= 0 에 대해 b^i p^{b-j} 는 F0 에 속한다. F0 는 매끄러운 함수와의 곱, eps^{-k} 와의 곱에 닫혀 있다.

증명. l(eps) := -log(1-eps)/eps 는 [0, 1/2] 에서 해석적이고 l >= 1. p^b = exp(b log(1-eps)) = exp(-x^2 l(eps)/eps).
eps > 0 에서 p^b 의 임의의 편미분은 (x, 1/eps, l 의 미분들의 다항식) x p^b 이고 p^b <= e^{-x_-^2/eps} 이므로 eps -> 0 에서 0 으로 간다 (eps^{-K} e^{-c/eps} -> 0).
(0, eps_0] x [x_-, x_+] 위의 매끄러운 함수의 모든 편미분이 eps = 0 까지 연속으로 (값 0 으로) 이어지면 U 에서 매끄럽다 (평균값 정리로 차례로).
b^i = x^{2i} eps^{-2i}, p^{-j} 는 매끄러운 인자이고, eps^{-k} 를 곱해도 같은 논법이 된다. 끝.

따라서 (모두 정확한 식)

    xi(p) = al p^a + rho eps^2 p^b/x^2,   xi'(p) = A_p + rho p^{b-1},   xi''(p) = V_a + rho (b-1) p^{b-2},
    xi(1) = al + rho eps^2/x^2,   B = xi''(1) = rho x^2/eps^2 + v_a - rho                                                  (A.2)

에서 xi(p) - al p^a, xi'(p) - A_p, xi''(p) - V_a 는 납작하다.

### 1.2 틈 (a): u 의 매끄러움, t 와 1/t 의 한계

Phi(u, th) := -log u - (1-u) - th (1-u)^2/u, (u, th) 는 (0,1) x (0,1/2). [E] 보조정리 3.1 의 F 는 th = theta = xi(p)/(p xi'(p)) 에서의 Phi(., th) 이다.

    d_u Phi = (1-u)(th(1+u) - u)/u^2.                                                                                      (A.3)

(직접 미분: -1/u + 1 + th[2(1-u)/u + (1-u)^2/u^2] = (1-u)/u^2 [-u + th(2u + 1 - u)].)

**(A.4)** 0 < th <= 1/3 이면 Phi(., th) 의 (0,1) 안의 근 u* 는 하나뿐이고

    (e th/8)^2 < u* < u_c := th/(1-th),   d_u Phi(u*, th) > 0.

증명. (A.3) 에서 Phi 는 (0, u_c] 에서 순증가, [u_c, 1) 에서 순감소이고 Phi(1) = 0 이므로 Phi(u_c) > 0. u -> 0 에서 Phi -> -무한대 이므로 근은 (0, u_c) 에 하나.
거기서 th(1+u*) - u* = th - (1-th) u* > 0 이므로 d_u Phi(u*) > 0 (근은 임계점 u_c 가 아니다).
하한: 근에서 th(1-u)^2/u = log(1/u) - (1-u) < log(1/u). th <= 1/3 이면 u < u_c <= 1/2 라 (1-u)^2 > 1/4.
따라서 th/4 < u log(1/u) = sqrt(u) [sqrt(u) log(1/u)] <= (2/e) sqrt(u) (sqrt(u) log(1/u) 의 최댓값은 u = e^{-2} 에서 2/e). 끝.

**(A.5) u 의 매끄러움.** (A.4) 와 음함수 정리로 u* = Ufn(th) 는 (0, 1/2) 에서 해석적이다. (A.2) 에서

    theta = (1/a) (1 + phi_1)/(1 + phi_2),   phi_1 = a rho eps^2 p^{b-a}/((1-rho) x^2),   phi_2 = rho p^{b-a}/(1-rho),          (A.6)

phi_1, phi_2 는 납작하다 (그리고 phi_1 = (a/b) phi_2 < phi_2 이므로 theta < 1/a <= 1/3). 따라서 theta - 1/a 는 납작하고, u = Ufn(theta) 는 매끄럽고 u - u_a 도 납작하다 (u_a = Ufn(1/a)).
즉 u 는 (eps, x) 에 지수적으로 작은 만큼만 의존한다: u - u_a = Ufn'(1/a)(theta - 1/a)(1 + o(1)), theta - 1/a = -(rho/(a(1-rho))) p^{b-a} (1 + O(eps^2)).

**(A.7) t 와 1/t 의 한계 (명시적).** p >= 1/2 이면 (eps, x, b 에 무관하게. 조밀 구간도 필요 없다)

    e(1-rho)/(8 sqrt(2) a) <= t <= sqrt(2^{a-3}/(1-rho)).

증명. t^2 = p u/xi'(p). xi' 는 증가하고 xi'(1) = 1 이므로 A_p <= xi'(p) <= 1. (A.6) 에서 phi_1 >= 0, 0 <= phi_2 <= rho/(1-rho) (p^{b-a} <= 1) 이므로 theta >= (1-rho)/a.
(A.4) 로 u > (e theta/8)^2 >= (e(1-rho)/(8a))^2 이고 t^2 >= p u >= u/2. 위로는 u < 1/2 이므로 t^2 <= p u/A_p = u p^{2-a}/(1-rho) <= 2^{a-3}/(1-rho). 끝.
U 위에서는 더 좋게 t 가 매끄럽고 t -> t_0 = sqrt(u_a/(1-rho)) (아래). 이것이 e1proof/E1.md 의 전제 (H) 다.

대조: a1_lemA.py. 출력 a1_out.txt 의 "F'(u)" (양수: 2.18 (a=4), .495 (a=3), 20.5 (a=8)), "u<th/(1-th) True", "(u-u_a)/p^b" (b = 640 ~ 10485760 에서 -.61 ~ -.57 로 수렴, a=4, rho=.6), "(th-1/a)/p^b" (-.40 ~ -.375. 식 (A.6) 의 계수 -(rho/(a(1-rho))) p^{-a} -> -.375 와 일치).

### 1.3 틈 (c): w = u_a (a-1) < 1

**(A.8)** 모든 실수 a > 2 에서 u_a (a-1) < 1.

증명. (A.4) 에 th = 1/a 를 넣으면 u_c = (1/a)/(1 - 1/a) = 1/(a-1) 이고 u_a < u_c. 끝.

같은 것을 부호 비교로 직접: s := a-1 > 1, u = 1/s 에서 (1-u)^2/(a u) = (s-1)^2/(s(s+1)), 따라서

    Phi(1/s, 1/a) = log s - (s-1)/s - (s-1)^2/(s(s+1)) = log s - 2(s-1)/(s+1) =: phi(s),
    phi(1) = 0,   phi'(s) = 1/s - 4/(s+1)^2 = (s-1)^2/(s(s+1)^2) > 0   (s > 1).

즉 u = 1/(a-1) 에서 방정식의 좌변 log(1/u) 이 우변보다 크다. Phi(., 1/a) 는 (0, 1/(a-1)] 에서 순증가이고 근에서 0 이므로 근은 1/(a-1) 보다 왼쪽에 있다. 끝.
(같은 논법으로 유한 b 에서도 u < theta/(1-theta) 이다. t sqrt(v) < 1 은 이것과 다르며, U 위에서 t sqrt(v) -> sqrt(w) < 1 로부터 eps_0 가 작을 때 나온다.)

대조: a1_lemA.py 첫 표. a = 3, 4, 5, 8, 20, 100, 1000, 10^6 에서 w = .7100, .5864, .5154, .4084, .2874, .1870, .1251, .0643, phi(a-1) = .0265, .0986, .1863, ... > 0.
w log a 는 .78 ~ .89 (w ~ 1/log a 로 0 에 간다는 proof.md 의 말과 맞는다. 이 점근식은 증명하지 않았다).

### 1.4 나머지 양과 틈 (b): 전개

a' := xi'(p) 로 쓴다 (차수 a 와 다른 기호). 아래 식은 모두 [E] (1.3), (3.1) 의 정의를 x, eps 로 다시 쓴 정확한 식이고, 오른쪽은 U 에서 매끄러운 함수들의 유리식 또는 제곱근 (분모와 근호 안은 eps_0 가 작으면 양수) 이다.

    t = sqrt(p u/a'),                      t_0 = sqrt(u_a/(1-rho)),
    1 - a' = rho + (1-rho)(1 - p^{a-1}) - rho p^{b-1} = rho + v_a eps + O(eps^2)   (>= rho/2),
    M := m/eps = 1/((1-a') t),             M_0 = 1/(rho t_0),
    beta eps = t - eps M,                  (값 t_0)
    b_0 = (1-u)/(a' t),                    ((1-u_a)/((1-rho) t_0))
    v = V_a + 납작,  lambda = 1/t + v t,   lambda_0 = 1/t_0 + v_a t_0,
    h = b_0 xi(p) + a' t,                  h_0 = (1-u_a)/(a t_0) + (1-rho) t_0 = lambda_0/a,
    eps^2 B = rho x^2 + (v_a - rho) eps^2,
    n = m sqrt(B) = M sqrt(eps^2 B),       n_0 = x/(t_0 sqrt(rho)),
    Y := y eps = 1/M + eps^2 B M,          Y_0 = rho t_0 + x^2/t_0 = 1/M_0 + rho x^2 M_0.                                  (A.9)

(a h_0 = lambda_0 의 확인: a h_0 - lambda_0 = -u_a/t_0 + (1-rho) t_0 = 0, t_0^2 = u_a/(1-rho).)

**전개 (틈 (b)).** D_1 := (xi(1) - xi(p))/eps 로 두면 E - h = beta (xi(1) - xi(p)) + m - a' t 에서 (beta = (t - eps M)/eps, m = eps M 를 넣어)

    (E - h)/eps = (t - eps M) D_1/eps + M - a' t/eps = t (D_1 - a')/eps + M (1 - D_1).                                     (A.10)

(A.10) 은 정확한 항등식이다. 그리고 (A.2) 로

    D_1 = al (1 - (1-eps)^a)/eps + rho eps (1 - p^b)/x^2 = (1-rho) - (v_a/2) eps + rho eps/x^2 + O(eps^2),
    a'  = (1-rho)(1-eps)^{a-1} + rho p^{b-1}             = (1-rho) - v_a eps + O(eps^2),
    D_1 - a' = eps (v_a/2 + rho/x^2) + O(eps^2),   1 - D_1 = rho + O(eps).                                                 (A.11)

D_1 과 a' 는 매끄럽고 D_1 - a' 는 eps = 0 에서 0 이므로 (D_1 - a')/eps 도 매끄럽다 (아다마르 보조정리). 따라서 (E-h)/eps 는 매끄럽고 eps = 0 에서

    (E - h)/eps -> t_0 (v_a/2 + rho/x^2) + rho M_0 = v_a t_0/2 + rho t_0/x^2 + 1/t_0 = Y_0/x^2 + v_a t_0/2.                (A.12)

이것이 proof.md 의 "eps [t v_a/2 + 1/t + t rho/x^2] + O(eps^2)" 이다.

**T.** T = (1/2) log(t/m) - (1/2) beta (E - h) = (1/2) log(1/eps) + (1/2) log(t/M) - (1/2)(t - eps M) (E-h)/eps. 따라서 T - (1/2) log(1/eps) 는 매끄럽고 eps = 0 에서

    (1/2) log(rho t_0^2) - (1/2)[v_a t_0^2/2 + rho t_0^2/x^2 + 1] = (1/2) log(rho t_0^2) - w/4 - rho t_0^2/(2x^2) - 1/2,   w = v_a t_0^2 = (a-1) u_a.

rho t_0^2 = x^2/n_0^2 를 넣으면 T - (1/2) log(x^2/eps) -> -log n_0 - 1/(2 n_0^2) - 1/2 - w/4 = C(n_0) - w/4.                         (A.13)

매끄러운 함수는 조밀 집합 U 에서 테일러 정리로 |양 - 극한| <= C eps 를 고르게 만족한다 (C 는 a, rho, x_-, x_+ 에만 의존). 이것으로 보조정리 A 의 모든 항목이 증명됐다. 끝.

대조: a1_lemA.py 둘째 부분. (a, rho, x) = (4, .6, .45), (3, .3, .35), (8, .8, .4), (3, .05, .1), b = 640 ~ 10485760.
"분해 잔차" 는 (A.10) 의 양변의 차 (1e-40 이하, 정밀도 한계). 각 양의 (값 - 극한)/eps 가 b 를 16384 배 해도 거의 그대로다. 예 (a=4, rho=.6, x=.45, b = 640 -> 10485760):
t .711 -> .699, M -6.83 -> -7.15, Y .460 -> .390, (E-h)/eps -7.51 -> -7.99, n -2.34 -> -2.49, T 쪽 7.54 -> 8.09.
(rho = .05, x = .1 에서는 b = 640, 2560 의 값이 아직 다르다. p^b = e^{-x sqrt b} 가 그때는 작지 않기 때문이고 b >= 40960 에서 안정된다.)

### 1.5 6절의 한 줄: Sigma(E) > T

n < 1 (m < 1/sqrt B) 이면 Theta_B(y) = B m^2/2 - log m = n^2/2 + log(1/eps) - log M. [E] (1.1) 의 이차형식은

    Q_2 := (E, y) [[xi(1), 1],[1, 1+B]]^{-1} (E, y)^T = [ eps^2 (1+B) E^2 - 2 eps E Y + xi(1) Y^2 ] / [ eps^2 (xi(1)(1+B) - 1) ],

eps^2 (1+B) = rho x^2 + (1 + v_a - rho) eps^2, eps^2 (xi(1)(1+B) - 1) = al rho x^2 + O(eps^2) (>= al rho x_-^2/2), E = h + O(eps). 따라서 Q_2 는 매끄럽고 Q_2 -> h_0^2/al + Y_0^2/(rho x^2).

    Sigma(E) >= Sigma(E, y) = 1/2 + Theta_B(y) - Q_2/2 = log(1/eps) + S(eps, x),   S 매끄러움,
    S(0, x) = 1/2 + n_0^2/2 + log(rho t_0) - (1/2)(h_0^2/al + Y_0^2/(rho x^2)).                                            (A.14)

(A.13) 과 합치면 Sigma(E) - T >= (1/2) log(1/eps) - C_S, C_S := sup_U |S - (T - (1/2) log(1/eps))|. 따라서 eps < e^{-2 C_S} 이면 Sigma(E) > T. 끝.
대조: a1_out.txt 의 "Sigma(E,y)-log(1/eps)" 와 "극한" (a=4: -3.437 (b=640) -> -3.69998 (b=10485760), 극한 -3.70220, 차/eps 는 14.9 ~ 15.95 로 안정), "Sigma(E,y)-T" (.43, .71, 1.02, 1.35, 2.03, 2.72: b 가 4배 될 때마다 (1/2) log 2 = .35 씩 는다).

### 1.6 보충: 식 (1.3) (n 이 [delta, 1-delta] 이면 x 가 조밀 구간에 있다)

proof.md 는 이것을 보조정리 A 에서 바로 끌어냈지만, 보조정리 A 는 조밀 구간 안의 말이라 구간 밖의 한계가 따로 필요하다. p >= 1/2, b >= 2a 에서:

- n >= c_1 x, c_1 = sqrt(rho/2)/t_max, t_max = sqrt(2^{a-3}/(1-rho)).  [M = 1/((1-a') t) >= 1/t_max ((A.7), 1-a' <= 1), eps^2 B >= rho x^2 (1 - 1/b).]
- n <= C_1 max(x, b^{-1/2}), C_1 = 64 a/(e rho (1-rho)).  [t >= t_min ((A.7)), 1 - a' >= rho(1 - p^{b-1}) >= rho min(1, (b-1) eps)/2, B <= 2b:
  n = eps sqrt(B)/((1-a') t) <= 2 sqrt(2) x/(rho t_min min(1, (b-1) eps)), 그리고 (b-1) eps < 1 이면 eps sqrt(b)/((b-1) eps) <= 2 b^{-1/2}.]

따라서 x_+ := 1/c_1, x_- := delta/(2 C_1), b >= (2 C_1/delta)^2 로 잡으면 delta <= n <= 1 - delta 는 x 가 [x_-, x_+] 임을 뜻한다. (상수는 엉성하다.)
대조: a2_range.py (a2_out.txt). (4, .6), (3, .05), (20, .95), b = 640, 40960, x = .002 ~ 6. 작은 x 에서 n sqrt(b) 는 약 6 (a=4), 43 (a=20, rho=.95) 로 b 에 무관하다 (C_1 = 392, 9900 이하).
x = 6, b = 640 (eps = .24) 의 n = .93 (a=20, rho=.95) 은 p >= 1/2 이지만 c_1 x < 1 인 경우라 모순이 아니다 (c_1 이 아주 작다). proof.md 0절의 주의 (eps 가 작아야 한다) 와 같은 현상이다.

---

## 2. 보조정리 R (i)

### 2.0 요약 (먼저 읽을 것)

- 증명된 한계는 p^{b/2} 가 아니라 **p^b + chi^2**, chi^2 = (k^2/p)^b 이다 (쌍). 삼중점 L2 와 L1 에서는 z 와 다른 점의 겹침이 p 이하라 **p^b** 다.
- k = p + kappa eps 로 쓰면 chi^2 = p^b (1 + kappa eps/p)^{2b} ~ p^{b(1 - 2 kappa)}. kappa <= 0 이면 차이는 b p^b 크기, kappa > 0 이면 chi^2 크기다.
  **"C b^C p^{b/2} 이하" 는 k^2 <= p^{3/2} (kappa <= 1/4 - O(eps)) 일 때만 참이다.** kappa 가 1/4 를 넘으면 거짓이다 (수치: kappa = .4, b = 40960 에서 차이/p^{b/2} = 8e11).
  (C3) 의 k_2 = p + eps/5 는 범위 안이다 (그때 한계는 p^{.6 b}).
- 미분: 오일러 자료 위에서, 차이의 1, 2계 편미분도 같은 한계 (b 의 거듭제곱이 더 붙음) 를 만족한다. 단 쌍 지수는 Theta_V(mu) 항 때문에 **가장자리 mu = 2 sqrt(V_a) 에서 멀어야** 한다.
  가장자리에서는 값의 차만 O(b p^b) 이고, 1계 미분의 차는 sqrt(b) p^{b/2} 크기이며 2계 미분의 차는 유계가 아니다 (2.6).

### 2.1 축소 모형과 축소 지수의 정의

배치: 단위 구의 점 tau_i 와 반지름 sqrt(p) 구의 점 z_j (쌍: tau, z. 삼중점: z, tau, tau'. L1: z, z'). 점들은 일차독립, 생성 공간의 차원 = 점의 수.

**정확한 지수** 는 [E] (2.1):  K = n/2 + sum Theta_{V_i}(mu_i) + (1/2) log det G - (1/2) log det xi'(G) - Q/2,  Q = d^T S^{-1} d.

**오일러 좌표.** 각 z_j 에서 자료를 (값, 접선 미분들, zeta_j) 로 적는다:

    zeta_j := z_j.grad f(z_j) - a f(z_j) = (b - a) g(z_j)                                                                  (R.1)

(f_a, g 가 a, b 차 동차라서). tau_i 에서는 (값, 지름 미분, 접선 미분) 을 그대로 둔다: f(tau) = f_a + g, tau.grad f = a f_a + b g.
zeta 를 뺀 범함수들의 벡터를 X, 그 자료를 d 라 쓴다 (쌍: X = (f(tau), tau.grad f(tau), d_e f(tau), f(z), d_t f(z)) 5개. 삼중점 11개. L1 4개). 좌표 변환은 가역 선형이라 Q 는 그대로다.
"오일러 자료" 는 모든 zeta_j = 0 인 자료다. 쌍에서는 zeta = sqrt(p) l' - a h', 한 점에서는 zeta = p lambda - a h.

**축소 모형.** g 를 단위 구의 점들에서만 남긴다: f_red = f_a + g 1_{|x| = 1}. 즉 X 의 공분산에서 g 의 기여 가운데 (tau_i, tau_i') 블록만 남기고, z_j 가 끼는 것은 0 으로 둔다. 이 공분산을 P_red 라 한다.

    K_red := n/2 + sum_i Theta_B(y_i) + sum_j Theta_{V_a}(mu_j) + (1/2) log det G - (1/2) log det A_red - (1/2) d^T P_red^{-1} d,          (R.2)

A_red 는 xi'(G) 에서 z 가 끼는 성분의 xi' 를 A_. 로 바꾼 것, z_j 의 곱수는 오일러 관계로 정한 것 (한 점: lambda_E = a h/p. 쌍: mu = a h'/p - k rho'/(sqrt(p) sqrt(p-k^2))).
T_red, L2_red := K_red(삼중점) - 2 T_red(E, y, p, h, 0) + c_red(h), L1_a := K_a(쌍 z, z') - 2 c_red(h) (순수 a 모형) 로 둔다.

닫힌 꼴과의 관계 (수치 확인): 이 정의대로 계산한 T_red (rlib.py 의 `Kred`) 는 proof.md 2절의 닫힌 식 (33-family/red.py 의 `Tred`) 과 1e-62 이하로 같다 (r1_pair.py 의 "닫힌식-rlib" 의 실수부. b = 640, 2560, 두 자료, 아홉 점. 허수부가 붙은 줄은 red.py 의 Th 가 |mu| < 2 sqrt V 에서 복소수를 내기 때문이고 실수부는 같다).
L2_red 는 e1check/red3.py 의 닫힌 꼴 `L2red` 와 1e-72 이하로 같다 (b 가 크면 1e-140 대까지) (r2_triple.py 의 "닫힌식-축소모형", 두 자료, b = 640 ~ 40960, c 는 -.99 부터 r = .001 까지).
쌍의 닫힌 식의 유도는 proof.md 2절에 있다. 삼중점의 닫힌 꼴 (대칭 조합으로 4x4 로 줄이는 것) 의 유도는 여기 적지 않았다 [틈 R1: 수치로만 확인].

### 2.2 보조정리 S (오일러 방향의 처리)

Z := (zeta_j)_j, Sig_Z := N Cov(Z) = (b-a)^2 (rho/b) ((z_j.z_j')^b)_{jj'} (점들이 일차독립이면 양의 정부호).
P_ex := N Cov(X | Z) = P - C Sig_Z^{-1} C^T (P = N Cov X, C = N Cov(X, Z)).

**보조정리 S.** (a) 임의의 자료 (d, zeta) 에 대해 정확한 이차형식은

    Q(d, zeta) = zeta^T Sig_Z^{-1} zeta + (d - e)^T P_ex^{-1} (d - e),   e := C Sig_Z^{-1} zeta = E[X | Z = zeta].                 (R.3)

특히 오일러 자료에서 Q = d^T P_ex^{-1} d.
(b) P_ex 는 "g 를, g(z_j) = 0 (모든 j) 을 조건으로 한 가우스 장 g~ 로 바꾼 모형" 에서의 X 의 공분산이다:

    P_ex = P_a + J Cov(gam~) J^T,   P_red = P_a + J Cov_red(gam) J^T,                                                        (R.4)

여기서 P_a 는 f_a 쪽 공분산, gam 은 g 의 범함수들 (tau_i 에서 값과 접선 미분, z_j 에서 접선 미분. z_j 에서의 값은 g~ 에서 0),
J 는 gam 을 X 에 넣는 행렬 (g(tau) 는 값에 1, 지름 미분에 b 로 들어가고 접선 미분은 그대로) 로 ||J||^2 <= 1 + b^2, Cov_red(gam) 은 tau 블록의 (조건 없는) 공분산과 0.

증명. (a) 는 가우스 벡터 (X, Z) 의 밀도를 Z 의 밀도와 X | Z 의 밀도로 나눈 것 (블록 역행렬 공식). (b) Z 는 g 만의 범함수이고 f_a 와 독립이므로, Z 를 조건으로 하는 것은 g 만 바꾼다. 끝.

요점: 축소 행렬 "S_a + S_g^{tau tau}" 는 전체 좌표에서는 특이하다 (zeta 방향의 분산이 0). (R.3) 은 그 방향을 먼저 떼어 낸다.
zeta 방향의 정확한 분산은 b p^b 크기로 아주 작아서, 오일러 관계를 p^b 보다 크게 어기는 자료는 zeta^T Sig_Z^{-1} zeta 로 막힌다 (이것이 (ii) 의 내용).
남은 X 좌표에서는 P_red 가 정칙이고 (2.4), P_ex - P_red 가 작다 (2.3). 그래서 보통의 섭동 논법이 된다.
zeta 를 조건으로 하면서 tau 쪽 g 의 공분산이 Cov(g(tau), g(z))^2/Var g(z) 만큼 줄어드는데, 이것이 chi^2 항의 출처다 (교차 블록 k^b 보다 크다, k > p 일 때).

### 2.3 P_ex - P_red

**쌍.** gam = (g(tau), d_e g(tau), d_x^ g(z)) (e 는 z = k tau + r e, r = sqrt(p - k^2) 인 단위 벡터, x^ = (r tau - k e)/sqrt p). N Cov 는 (rho/b)(x.y)^b 의 미분으로:

    Var g(z) = (rho/b) p^b,  Cov(g(tau), g(z)) = (rho/b) k^b,  Cov(d_e g(tau), g(z)) = rho k^{b-1} r,  Cov(d_x^ g(z), g(z)) = 0,
    Var d_x^ g(z) = rho p^{b-1},  Cov(d_x^ g(z), g(tau)) = rho k^{b-1} r/sqrt p,
    Cov(d_x^ g(z), d_e g(tau)) = rho k^{b-1} (x^.e) + rho (b-1) k^{b-2} (x^.tau)(e.z) = rho k^{b-2} (-k^2 + (b-1) r^2)/sqrt p.

따라서 Del_g := Cov(gam~) - diag(rho/b, rho, 0) 는

    Del_g = [[ -(rho/b) chi^2,    -rho chi^2 r/k,          rho k^{b-1} r/sqrt p                 ],
             [  .,                -rho b chi^2 r^2/k^2,    rho k^{b-2}(-k^2 + (b-1) r^2)/sqrt p ],
             [  .,                 .,                      rho p^{b-1}                          ]],    P_ex - P_red = J Del_g J^T.   (R.5)

k 가 [1/2, sqrt p), p >= 1/2 이면 각 성분이 (k^b = chi p^{b/2} <= (chi^2 + p^b)/2 를 써서) 6 rho b (chi^2 + p^b) 이하이고

    || P_ex - P_red || <= 25 rho b^3 (p^b + chi^2).                                                                        (R.6)

대조: r1_pair.py 의 "|P_ex-P_red-J Del J'|/|P_ex-P_red|" (1e-62 ~ 1e-132, 즉 (R.5) 는 정확), "|P_ex-P_red|/(b^3(p^b+chi2))" (1.5e-6 이하. 실제 크기는 b (p^b + chi^2) 정도).
그리고 e 의 닫힌 꼴: e = (zeta/(b-a)) ((k/p)^b, b (k/p)^b, b (k/p)^b r/k, 1, 0), zeta^T Sig_Z^{-1} zeta = zeta^2 b/((b-a)^2 rho p^b).                         (R.7)
대조: r3_deriv.py (1) 의 "잔차/Q" (식 (R.3), (R.7) 로 계산한 Q 와 6x6 행렬로 직접 계산한 Q. 1e-87 ~ 1e-158).

**삼중점** (z.tau = z.tau' = p). gam = (d_t g(z) 2개. g(tau), d_s g(tau) 2개. tau' 도 같이) 8개. u := Cov(gam, g(z)).
Cov(d_t g(z)) = rho p^{b-1} I (t 가 z 에 수직), |Cov(d_t g(z), g(tau))| <= rho p^{b-1}, |Cov(d_t g(z), d_s g(tau))| <= rho b p^{b-2},
u 의 성분: (0. (rho/b) p^b, rho p^{b-1} (s.z)), |s.z| <= sqrt(p - p^2). 따라서 |u|^2/Var g(z) <= 2 (rho/b) p^b + 2 rho b eps p^{b-2}, 그리고

    || P_ex - P_red || <= (1 + b^2) || Cov(gam~) - Cov_red(gam) || <= 32 rho b^3 p^b   (p >= 1/2),  q 에 무관.               (R.8)

e 의 성분은 (zeta/(b-a)) x (1, 0, 0; 1, b, b (s.z)/p; 같은 것) 이라 |e| <= 4 |zeta|. zeta^T Sig_Z^{-1} zeta 는 쌍, 한 점과 같은 값이라 L2 = K - 2T + c 에서 정확히 상쇄된다.
대조: r2_triple.py 의 "|Pex-Pred|/(b^3 p^b)" (3e-6 이하).

**L1** (z, z', |q| < p). gam = (d_t g(z), d_t' g(z')). 조건부 공분산은 양의 준정부호이고 조건 없는 것 이하이므로

    0 <= P_ex - P_a <= Cov(gam) 의 노름 <= 2 rho p^{b-1},   q 에 무관 (q -> +-p 에서도).                                    (R.9)

따라서 오일러 자료에서 Q_ex <= Q_a 이다. 대조: r2_triple.py 의 L1 줄 "최소 고윳값/p^b" (0, 반올림 한계) 와 "노름/(2 rho p^(b-1))" (.5 ~ .59).

### 2.4 축소 행렬의 최소 고윳값

**보조정리 N (순수 a 모형의 정칙성, 명시적).** x_1, ..., x_n (n <= 3, |x_i| <= 1) 이 R^n 에서 일차독립, A = [x_1 ... x_n], sig := A 의 최소 특잇값. a >= 3.
(i) 범함수 f_a(x_i), x_j.grad f_a(x_i) (j != i) 의 N 공분산 행렬의 최소 고윳값은 al sig^{2a} 이상.
(ii) 범함수 f_a(x_i), t.grad f_a(x_i) (t 는 생성 공간 안에서 x_i 에 수직인 정규직교 기저) 의 N 공분산 행렬의 최소 고윳값 lam_a 는

    lam_a >= al sig^{2a+2}/(8a^2 + 4).

증명. (i) a 차 형식의 공간에 봄비에리 내적 <x^alpha, x^beta> = delta alpha!/a! 를 준다. f_a = sqrt(al) sum sqrt(a!/alpha!) g_alpha x^alpha (g_alpha 독립 표준 정규) 이므로
선형 범함수 L 에 대해 N Var L(f_a) = al sup_F L(F)^2/||F||^2. 그리고 ||F o M|| <= ||M||^a ||F|| (형식은 대칭 텐서이고 F o M 은 (M^T) 의 a 중 텐서곱의 작용).
L = sum c_i f(x_i) + sum_{i != j} c_ij x_j.grad f(x_i) 에 대해 F~ := sum c_i y_i^a + sum c_ij y_i^{a-1} y_j, F := F~ o A^{-1} 로 시험한다.
(F o A)(e_i) = F(x_i) 는 F~ 의 y_i^a 의 계수, d_{y_j}(F o A)(e_i) = x_j.grad F(x_i) 는 y_i^{a-1} y_j 의 계수이고, a >= 3 이면 이 단항식들은 서로 다르다. 따라서 L(F) = |c|^2,
||F~||^2 = sum c_i^2 + sum c_ij^2/a <= |c|^2, ||F|| <= sig^{-a} |c|. 그러므로 N Var L >= al sig^{2a} |c|^2.
(ii) t = sum_j be_j x_j (be = A^{-1} t, |be| <= 1/sig). 오일러 관계로 t.grad f_a(x_i) = sum_{j != i} be_j x_j.grad f_a(x_i) + a be_i f_a(x_i).
계수의 변환 c -> c': c'_ij = sum_k c_ik be^{(k)}_j, c'_i = c_i + a sum_k c_ik be^{(k)}_i. 행렬 B = (be^{(k)}_j)_{j != i, k} 는 B^T G B = I (G 는 x_j 를 x_i 의 수직 공간에 사영한 것의 그람 행렬, ||G|| <= 2) 를 만족하므로 |c'_{i.}|^2 >= |c_{i.}|^2/2.
|c_i| <= |c'_i| + (a sqrt 2/sig)|c_{i.}| <= |c'_i| + (2a/sig)|c'_{i.}|. 합치면 |c|^2 <= (8a^2 + 4) sig^{-2} |c'|^2. (i) 과 합친다. 끝.

sig 의 값: 쌍 (tau, z): 그람 행렬의 행렬식 p - k^2 = p s, 대각합 <= 2 이므로 sig^2 >= p s/2. L1: sig^2 = p - |q|. 삼중점: det G = p eps^2 (1 - c^2), sig^2 >= det G/9.

**(R.10) P_red 의 최소 고윳값.** b >= 2a 이면, 단위 점이 하나 (쌍) 일 때 q^b 를 0 으로 읽어,

    lam_min(P_red) >= min(lam_a, 4 rho) (1 - |q|^b)/(56 b).

증명. X 의 선형 결합의 계수를 c 라 하자. 단위 점 tau_i 에서 값, 지름, 접선의 계수를 (c_v, c_r, c_t) 라 하면 f_a 쪽으로는 (al_i := c_v + a c_r, c_t), g 쪽으로는 (be_i := c_v + b c_r, c_t) 가 들어간다. 독립이므로

    c^T P_red c = Var_a + Var_g >= lam_a (|al|^2 + |c_t|^2 + |c_z|^2) + Var_g,
    Var_g >= (1/2) Var(sum be_i g(tau_i)) - Var(sum c_{t,i}.grad g(tau_i)) >= (rho/(2b))(1 - |q|^b)|be|^2 - 2 rho |c_t|^2

((u+v)^2 >= u^2/2 - v^2. ((tau_i.tau_i')^b) 의 최소 고윳값은 1 - |q|^b. 접선 미분의 분산은 rho |c_t|^2 이고 점이 둘 이하).
Var_g >= 0 이므로 th := min(1, lam_a/(4 rho)) 를 곱해 더하면 c^T P_red c >= (lam_a/2)(|al|^2 + |c_t|^2 + |c_z|^2) + th (rho/(2b))(1 - |q|^b)|be|^2.
(c_v, c_r) = ((b al - a be)/(b-a), (be - al)/(b-a)) 이고 b >= 2a 면 c_v^2 + c_r^2 <= 7 (al^2 + be^2). 합치면 위 식. 끝.

**(R.10') 쌍의 더 좋은 하한.** lam_min(P_red) >= c_{a,rho} min(1/b, s^2), s = 1 - k^2/p.
증명 개요 (proof.md 2절의 조건부 분해). phi 의 4개 변수를 (phi(0), phi'(0)) 과 조건부 부분으로 나누면
c^T P_red c >= (rho/b) be^2 + (al, c_3)(Sig + diag(0, rho))(al, c_3)^T + al |c''|^2 이고 (c'' 는 z 쪽 계수에 회귀 계수를 더한 것, 변환은 유계),
Sig + diag(0, rho) 의 최소 고윳값 >= det/대각합 >= rho Sig_11/(al(1+a) + rho), Sig_11 = al sum_{j>=2} C(a,j) s^j (1-s)^{a-j} >= al C(a,2) 2^{-(a-2)} min(s, 1/2)^2. 끝.

대조: r1_pair.py 의 "lam_min/min(1/b,s^2)" (.26 ~ .35, 모든 b 와 점에서. 즉 (R.10') 의 꼴이 실제 크기다). r2_triple.py 의 "lam_min(Pred) ... /하한(R.10)" ((R.10) 의 우변으로 나눈 값. 1e7 이상, 즉 부등식은 성립하고 아주 엉성하다), "lam_a/하한(N)" (76 이상).
삼중점에서 실제 lam_min(P_red) 는 c = -.99 ~ .9 에서 4e-8 ~ 7e-5, r = .001 에서 1e-15 ~ 1e-13 (r 의 거듭제곱으로 작아진다).

### 2.5 섭동 보조정리 (미분 포함)

**보조정리 P2.** P, Del (대칭 행렬), d (벡터) 가 매개변수들의 C^2 함수이고, 0, 1, 2계 편미분에 대해 ||D^j P|| <= Lam (Lam >= 1), ||D^j Del|| <= del, |D^j d| <= D_m 이며 lam_min(P) >= lam (lam <= 1), del <= lam/2 라 하자.
그러면 qq := d^T [(P + Del)^{-1} - P^{-1}] d 는 j = 0, 1, 2 에서

    |D^j qq| <= 2 x 10^4 del Lam^2 D_m^2/lam^4,   j = 0 에서는 |qq| <= 2 del |d|^2/lam^2.

증명. A := P + Del, ||A^{-1}|| <= 2/lam. (P+Del)^{-1} - P^{-1} = -A^{-1} Del P^{-1}. D(A^{-1}) = -A^{-1}(DA)A^{-1}, D^2(A^{-1}) = 2 A^{-1}(DA)A^{-1}(DA)A^{-1} - A^{-1}(D^2 A)A^{-1} 에서
||D^i A^{-1}|| <= 72 Lam^i/lam^{1+i}, ||D^i P^{-1}|| <= 3 Lam^i/lam^{1+i} (i <= 2). 세 인자의 곱에 라이프니츠 (항 수 9 이하): ||D^j N|| <= 2000 del Lam^2/lam^4. d 와의 곱에 다시 라이프니츠. 끝.

매개변수 의존성. 쌍에서 tau = (1, 0), z = (k, r), r = sqrt(p - k^2), z 의 접선 (-r, k)/sqrt p 로 좌표를 잡으면 P_a 의 성분은 k, r, 1/sqrt p 의 다항식 (차수 <= 2a), P_red 의 g 쪽은 상수 (rho/b, rho, rho b),
(R.5) 의 성분은 b, k, 1/k, r, 1/sqrt p 의 다항식 x (chi^2, k^{b-2}, p^{b-1}). dr/dk = -k/r, d(chi^2)/dk = 2b chi^2/k 이므로 k 로 한 번 미분할 때마다 크기가 C b/r^2 배 이하로 는다:

    Lam <= C b s^{-3/2},   del <= C b^5 s^{-2} (p^b + chi^2)   (k >= 1/2).                                                (R.11)

삼중점은 [E] 의 좌표 (z = (sqrt p, 0, 0), tau = (sqrt p, sqrt eps, 0), tau' = (sqrt p, sqrt(eps) c, sqrt(eps (1-c^2)))) 에서 같고, q 로 미분할 때마다 C b/(eps^2 (1 - c^2)) 배 이하. L1 도 같다 (1 - q^2/p^2 의 거듭제곱).
자료 d 는 (E, y', h', rho') 의 일차식이라 그 방향 미분은 자명하다.

### 2.6 이차형식 밖의 항

- 쌍의 로그 행렬식: 정확한 것은 xi'(p) - xi'(k)^2 = (A_p - A_k^2) + e_1, e_1 = rho p^{b-1} - 2 rho A_k k^{b-1} - rho^2 k^{2b-2}. A_p - A_k^2 >= (1-rho) rho p^{a-1} (k^2 <= p 에서 항상).
  따라서 (1/2) log 의 차와 그 k 미분 (j <= 2) 은 C b^j (p^b + |k|^b) <= C b^j (p^b + chi^2) 이하.
- 삼중점: det xi'(G) = a'(1 - ka)(1 + ka - 2a') (a' = xi'(p), ka = xi'(q)) 이고 L2 의 로그 부분은 (기하 항) - (1/2) log[(1 - ka)(1 + ka - 2a')] + log(1 - a').
  축소는 a' 를 A_p 로 바꾼 것 (proof.md 9절의 -(1/2) log(1 - kap^2) 와 같다). 1 - A_p >= rho, 1 + ka - 2 A_p >= rho - v_a eps >= rho/2 이므로 차는 C p^b, q 미분은 C b^j p^b 이하. Theta 항은 L2 에서 정확히 상쇄된다 (계수 1 - 2 + 1, 2 - 2).
- L1: 로그 부분은 (1/2) log(p^2 - q^2) - log p - (1/2) log(1 - (xi'(q)/xi'(p))^2). xi'(q)/xi'(p) - (q/p)^{a-1} 의 크기는 C p^{b-a} 이하, 1 - (q/p)^{2a-2} >= 1 - |q|/p. Theta 항은 상쇄된다.
- 쌍의 Theta: Theta_V(mu) = (1/2) log V + Theta_1(mu/sqrt V), |Theta_1'| <= 1 이므로 |d_V Theta_V(mu)| <= 1/(2V) + |mu|/(2 V^{3/2}). V - V_a = rho (b-1) p^{b-2} =: dV. 따라서 **가장자리를 포함해 모든 mu 에서**

      | Theta_V(mu) - Theta_{V_a}(mu) | <= C (1 + |mu|) b p^b.                                                             (R.12)

  미분은 다르다. Theta_1' 은 x = 2 에서 1/2 차 횔더 연속일 뿐이다 (x > 2 에서 (x - sqrt(x^2 - 4))/2). 따라서 가장자리 근처에서 d_mu 의 차는 C sqrt(dV) = C sqrt(b) p^{b/2} 까지 커지고 (그 이상은 아니다), 2계 미분의 차는 유계가 아니다.
  |mu - 2 sqrt(V_a)| >= b^{-C_0} 인 곳에서는 두 함수가 (V, mu) 에 해석적인 같은 가지에 있고 (dV 가 b^{-C_0} 보다 훨씬 작으므로) 미분의 차가 C b^C dV 이하다.
  대조: r3_deriv.py (3). mu = 2 sqrt(V_a) + s dV 에서 1계 미분의 차/sqrt(dV) = .44 ~ .64 (s = .3, 1, b = 640 ~ 40960 에서 안정), 같은 것을 dV 로 나누면 7 -> 1100 -> 5e7 -> 2e17 로 발산. 값의 차/dV 는 -.42 로 안정.

### 2.7 진술과 증명

C_0 > 0 를 고정한다. 아래에서 C 는 a, rho, x_-, x_+, C_0 에만 의존하고, (eps, x) 는 U, eps_0 는 충분히 작다 (그러면 b^{-1/2} x_- <= eps 이고 p^b <= e^{-x_- sqrt b}).

**정리 R(i).**
(쌍) ga 를 (0,1) 에서 고정한다. k 가 [1/2, sqrt p), s = 1 - k^2/p >= b^{-ga} (우리 축척 k = p + kappa eps 에서는 s ~ eps (1 - 2 kappa) >= c b^{-1/2}), |(E, y', h', rho')| <= b^{C_0}, zeta := sqrt(p) l' - a h' 가 |zeta| <= b^{C_0} p^b 이면

    | T(E, y', k, h', l', rho') - T_red(E, y', k, h', rho') | <= C b^C (p^b + chi^2),   chi^2 = (k^2/p)^b.                    (R.13)

오일러 자료 (zeta = 0) 위에서, |mu - 2 sqrt(V_a)| >= b^{-C_0} 이면 (E, y', k, h', rho') 에 대한 차이의 1, 2계 편미분도 같은 꼴의 한계를 만족한다.
우변은 k <= p 이면 2 C b^C p^b 이하, k^2 <= p^{3/2} 이면 2 C b^C p^{b/2} 이하다.
(삼중점) c = (q - p)/eps 가 1 - c^2 >= b^{-C_0} 이고 자료가 (h, lambda), (E, y) 이면 (lambda 는 참값. zeta = p lambda - a h 는 0 이 아니고 (R.16) 으로 주어진다)

    | L2(q) - L2_red(q) | <= C b^C p^b,   q 에 대한 1, 2계 미분도 같다.                                                      (R.14)

(L1) |q| <= p (1 - b^{-C_0}) 이면 | L1(q) - L1_a(q) | <= C b^C p^b, q 에 대한 1, 2계 미분도 같다.                                (R.15)

증명. 참 자료의 zeta. xi(p) = al p^a + dX, a' = A_p + da, v = V_a + dv (dX = (rho/b) p^b, da = rho p^{b-1}, dv = rho (b-1) p^{b-2}) 로 쓰고 a al p^a = p A_p, p V_a = (a-1) A_p 를 쓰면
p lambda - a h = p/t + p v t - a b_0 xi(p) - a a' t = p [1/t - a' t/p - b_0 a'] + da (t + p b_0 - a t) + p dv t - a b_0 dX. 대괄호는 [E] (3.3) 으로 0 이다. 따라서 정확히

    zeta = p lambda - a h = rho (b - a) p^{b-1} (t + p b_0/b).                                                             (R.16)

t, b_0 는 유계 ((A.7), (A.9)) 라서 0 < zeta <= C b p^b. 대조: r3_out.txt 의 "(R.16) 상대 잔차" (1e-88 이하), zeta/(b p^b) = .42 ~ .43 (a=4, rho=.6. rho t_0 = .42), .21 ~ .22 (a=3, rho=.3).

(쌍) (R.3): Q = zeta^2 b/((b-a)^2 rho p^b) + (d-e)^T P_ex^{-1} (d-e). 첫 항 <= C b^{2 C_0} p^b. (R.7) 에서 |e| <= 4 b |zeta| (k/p)^b/(b-a) + |zeta| <= C b^{C_0}(chi p^{b/2} + p^b).
(R.6), (R.10) (또는 (R.10')), 보조정리 N 과 sig^2 >= p s/2: lam := lam_min(P_red) >= b^{-C}, ||P_ex - P_red|| <= C b^3 (p^b + chi^2) <= lam/2 (b 가 크면. 아래 주의).
보조정리 P2 (j = 0): |d^T P_ex^{-1} d - d^T P_red^{-1} d| <= C b^C (p^b + chi^2), 그리고 |(d-e)^T P_ex^{-1}(d-e) - d^T P_ex^{-1} d| <= (2/lam)(2|d||e| + |e|^2).
로그 행렬식과 Theta 는 2.6 (zeta != 0 이면 곱수가 zeta/p 만큼 달라지고 |Theta'| <= V^{-1/2} 라 C |zeta|). 미분은 보조정리 P2 와 (R.11), 2.6.
주의: 보조정리 P2 의 가정 del <= lam/2 는 b^C (p^b + chi^2) <= 1/2 꼴이다. chi^2 = (1-s)^b <= e^{-s b} <= e^{-b^{1-ga}} 이고 p^b <= e^{-x_- sqrt b} 이므로 b 가 크면 성립한다. ga < 1 을 가정에 넣은 이유가 이것이다.
(우리 축척에서는 chi^2 ~ e^{-(1 - 2 kappa) R}. kappa -> 1/2 이면 chi^2 -> 1 이 되어 축소 모형이 정확한 모형의 근사가 아니게 된다.)

(삼중점) 세 지수 K (삼중점), T (k = p, rho' = 0), c 에 (R.3) 을 쓴다. zeta^T Sig_Z^{-1} zeta 는 셋에서 같은 값이라 상쇄되고, |e| <= 4|zeta| <= C b p^b, (R.8), (R.10), 보조정리 N (sig^2 >= p eps^2 (1-c^2)/9),
1 - q^b >= 1 - e^{-r} >= min(1, r)/2, r = (1-c) R. 가정에서 모두 b 의 거듭제곱. 로그 부분은 2.6. 한 점: Q_1 = sig_zeta + (h - zeta/(b-a))^2/(al p^a) (P_ex = P_red = al p^a 로 정확히 같다). 미분은 보조정리 P2.

(L1) (R.9), 보조정리 N (sig^2 = p - |q| >= p b^{-C_0}), Sig_Z 의 최소 고윳값 (b-a)^2 (rho/b)(p^b - |q|^b) >= c b p^b min(1, b^{1-C_0}) 로 zeta^T Sig_Z^{-1} zeta <= C b^C p^b, |e| <= C b^C |zeta|. 로그 부분은 2.6. 끝.

### 2.8 수치: 차이의 실제 크기 (b = 640, 2560, 10240, 40960)

자료 (a, rho, x) = (4, .6, .45) (p^b = 1.0e-5, 1.2e-10, 1.5e-20, 2.5e-40) 와 (3, .3, .35). 출력 전체는 r1_out.txt, r2_out_4.txt, r2_out_3.txt, r3_out.txt.

쌍, 오일러 자료 (r1_pair.py. D := T_ex - T_red):

| 점 | 재는 양 | b=640 | 2560 | 10240 | 40960 |
|---|---|---|---|---|---|
| kappa = 0, 기준 자료 | D/(b p^b) | -.0866 | -.0794 | -.0763 | -.0748 |
| kappa = -.2 | D/(b p^b) | -.142 | -.142 | -.144 | -.145 |
| kappa = .2 | D/(p^b + chi^2) | -10.8 | -3.84 | -2.22 | -2.03 |
| kappa = .4 | D/(p^b + chi^2) | -.83 | -1.14 | -1.07 | -1.03 |
| kappa = .4 | D/p^{b/2} | -27 | -1.1e3 | -9.9e5 | -8.2e11 |
| kappa = .3 | D/p^{b/2} | 1.8 | -5.4 | -58 | -5.2e3 |

읽기: kappa <= 0 에서는 D = -(.07 ~ .15) b p^b (b 의 1제곱, p^b). kappa > 0 에서는 b >= 10240 에서 D = -(.5 ~ 2.5) chi^2 (b 의 거듭제곱 없음). kappa > 1/4 에서는 p^{b/2} 한계가 깨진다.
(a=3 자료도 같다: kappa = 0 에서 D/(b p^b) = -.047 (b = 640), kappa = .4 에서 D/(p^b + chi^2) = -.54.)

참 자료 (zeta != 0) 의 기준점: (T - T_red(E, y, p, h, 0))/(b p^b) = -.0128, -.0064, -.0032, -.0016 (a=4), 즉 -.33 sqrt(b) p^b. c_red(h)/p^b = -.65, -.63, -.61, -.61.

삼중점 (r2_triple.py. D2 := L2 - L2_red):

| c 또는 r | 재는 양 | b=640 | 2560 | 10240 | 40960 |
|---|---|---|---|---|---|
| c = -.99 | D2/(sqrt(b) p^b) | 1.34 | 1.31 | 1.30 | 1.30 |
| c = 0 | D2/p^b | -1.34 | -1.39 | -1.42 | -1.43 |
| r = .1 | D2/(sqrt(b) p^b) | .348 | .338 | .332 | .329 |

읽기: |D2| <= 1.4 sqrt(b) p^b = (1.4/x) R p^b, 즉 약 3 R p^b (proof.md 9절의 보고와 같다). r = .001 까지 유계.

L1 (r2_triple.py): q/p = .6 에서 (L1 - L1_a)/p^b = -.109, -.104, -.102, -.101 (b 의 거듭제곱 없음). q/p = .9999 에서는 (L1 - L1_a)/(b p^b) = .036, .033, .021, .005.

미분 (r3_deriv.py (2), 축척 변수 (kappa, y'/y, eta, rho') 에 대한 중심 차분, 오일러 자료):
kappa = .15 인 점에서 (d_kappa D)/D = 13, 30, 87, 183 (2R = 23, 46, 91, 182 에 다가간다: D ~ chi^2 ~ e^{2 kappa R}), (d_kappa^2 D)/D = 203, 1045, 7764, 33460 (~ (2R)^2).
다른 방향은 (dD)/D, (d^2 D)/D 가 b 에 거의 무관 (rho' 방향 2계가 약 10^3). 즉 미분은 b 의 거듭제곱 (kappa 한 번에 R = x sqrt(b)) 만 더 붙는다.

일반 zeta (r3_deriv.py (1)): zeta 를 참값의 30배로 해도 (T_ex - T_red)/(b (p^b + chi^2)) 는 유계 (b = 640 에서 -3.9, b >= 2560 에서 .12 이하).

---

## 3. 남은 틈과 proof.md 에서 고칠 곳

보조정리 A: 틈 없음. 1.6 (식 (1.3)) 은 부탁받은 범위 밖이지만 증명을 붙였다 (상수는 엉성).
w ~ 1/log a 는 수치로만 봤다 (쓰이지 않는다).

보조정리 R (i):
- [틈 R1] 삼중점의 축소 지수 (정의 (R.2)) 가 red3.py 의 4x4 닫힌 꼴과 같다는 것은 수치로만 확인했다 (1e-72 이하). E1.md 는 닫힌 꼴에서 출발하므로 둘을 잇는 유도가 한 번 필요하다. 쌍의 닫힌 식은 proof.md 2절에 유도가 있고 수치로도 같다.
- [틈 R2] 보조정리 P2 를 쓸 때의 Lam, del 의 미분 한계 ((R.11) 과 삼중점, L1 의 같은 말) 는 "성분이 다항식 x 지수항이고 미분 한 번에 b/r^2 배" 라는 논법으로만 적었다. 성분별 표는 만들지 않았다. 값 (j = 0) 의 한계는 (R.6), (R.8), (R.9) 로 완전하다.
- 고칠 문장 1: "차이는 C b^C p^{b/2} 이하" 는 k^2 <= p^{3/2} 에서만 참이다. 맞는 한계는 p^b + (k^2/p)^b. (C3) 의 범위 [p - kappa_a eps, p + eps/5] 에서는 p^{.6 b} 이하라 쓰임에는 지장이 없다.
- 고칠 문장 2: "미분도 그렇다" 는 쌍 지수에서 가장자리 mu = 2 sqrt(V_a) 근처를 빼야 한다. D1 이 "경계에서는 C^1" 이라 한 것과 같은 자리다. 값의 차는 가장자리에서도 O(b p^b).
- 고칠 문장 3: 참 자료 (h, lambda) 는 오일러 관계를 정확히 만족하지 않는다 (zeta 는 (R.16), 약 rho t_0 b p^b). (R.13) ~ (R.15) 는 |zeta| <= b^{C_0} p^b 인 자료까지 포함해 적었다.
- 다루지 않은 것: (ii), 느슨해진 제약 아래의 sup, q -> +-p 와 c -> +-1 의 끝 (가정 1 - c^2 >= b^{-C_0} 밖. 다만 (R.8), (R.9) 의 행렬 한계는 끝까지 고르다).

## 4. 파일 (모두 이 폴더)

- AR.md: 이 문서.
- a1_lemA.py, a1_out.txt: 보조정리 A (1.2 ~ 1.5).  a2_range.py, a2_out.txt: 1.6.
- rlib.py: 축소 모형의 지수 `Kred`, 공분산 `Pred`, 조건부 공분산 `Pex`.
- r1_pair.py, r1_out.txt: 쌍 ((R.5), (R.10'), 크기).  r2_triple.py, r2_out_4.txt, r2_out_3.txt: 삼중점과 L1 ((R.8), (R.9), (R.10), 보조정리 N, 크기).
- r3_deriv.py, r3_out.txt: (R.3), (R.7), 미분, 가장자리.
