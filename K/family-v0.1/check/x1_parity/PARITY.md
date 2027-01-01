# (C1), a 짝수이고 b 홀수인 경우: 정찰과 증명 초안 (2027-01-01)

상태: AI 초안. 작성자 본인의 수치 점검만 거쳤고 독립 심사는 0회다. 기존 파일은 고치지 않았다.
결론: **증명됨 (모든 단계를 아래에 씀, 독립 심사 전)**. 단, 원고의 기존 결과 넷을 그대로 인용한다 (7절). 그중 Subag 의 보조정리는 원래부터 컴퓨터 확인에 기댄다.

## 0. 요약

- 대상: xi(q) = ((1-rho)/a) q^a + (rho/b) q^b, a 짝수 (a >= 4), b 홀수, -p < q < 0. 원고는 이 경우를 뺐다 (c1.tex:243 Remark rem:c1-parity, MAIN.md 한계 3).
- 과제 설명의 전제 하나가 사실과 다르다. 띠의 축척은 q + p ~ 1/b 가 아니라 **1 - (q/p)^2 = tt p^(b-a)** (지수적으로 좁다). 1/b^2 인 것은 여유의 크기다. (DC.md:11, c1.tex:244 와 같다. 2절 표의 b(q+p) 열이 1e-74 까지 내려간다.)
- 새로 얻은 것:
  1. q = -p x 에서 L1 의 **정확한 닫힌 꼴** (2.4). 반사 대칭으로 6x6 이차형식이 3x3 으로 줄고 스칼라 식 하나가 된다. 정의 ([E] (2.1)) 와 50자리 일치.
  2. 띠 안의 **극한 함수** Phi(K, tau) (4.3), K = 4 H_g/(p sg) 는 띠 안의 위치, tau = t(1+em), em = p b_0/(b t).
     Phi(., t) 의 최댓값은 정확히 0 (K_* = 1/t - V t 에서), tau > t 이면 최댓값 M(tau) < 0 이고 M(t(1+e)) = -(1-w) e^2/4 + O(e^3).
     원고 Remark 의 어림식 sup L1 = -((1 - v t^2)/4)(p b_0/(b t))^2 이 이 전개의 주항으로 **유도된다**.
  3. 띠 밖은 L1 <= Q_a^u(x) + C p^(b-a)/sg (정확한 부등식), 띠 안은 L1 <= Phi(K, t') + C b p^(b-a) (1+K)^2.
  4. 따라서 b 가 크면 -p < q < 0 전체에서 L1(q) <= -c min(q^2, b^-2) < 0. b_0 > 0 이 음수가 되는 이유다 (b_0 = 0 이면 최댓값이 0 이 된다).
- 수치: a = 4, 6, 8, b = 641, 2561, 10241, 40961, rho = .2, .5, .6, .8, n 은 T = 0 끝과 .8, .95, .999 의 187개 조합에서 q in (-p, 0) 을 훑어 양수 0개.

## 1. 기호와 인용하는 사실

c1.tex 의 기호를 쓴다. al = (1-rho)/a, A_p = (1-rho) p^(a-1), H_g = H_g° = rho p^b (b_0/b + t/p) > 0, H_a = H_a° = h - H_g,
u^2 = u_°^2 = H_a^2/(al p^a), ghat^2 = b H_g^2/(rho p^b), lambda = (a H_a + b H_g)/p (c3.tex:57).
추가 기호:

    x = -q/p in (0,1),  sg = 1 - x^2,  P = p^(b-a),  pi = rho P/(1-rho) = rho p^(b-1)/A_p,
    V = (1-rho)(a-1) p^(a-2)  (= al a (a-1) p^(a-2), 순수 부분의 xi''),  w = V t^2,
    t' = H_g/(rho p^(b-1)) = t (1 + em),  em = p b_0/(b t) > 0,
    lam_a = a H_a/p,  lam_0 = 1/t + V t,  K_* = 1/t - V t,
    K = 4 H_g/(p sg)   (띠 안의 위치. sg -> 0 이면 K -> 무한대).

인용하는 사실 (원고와 [E] 에서, 다시 증명하지 않음):

- (F1) L1 의 식 (c1.tex:12, (c1-L1)): L1(q) = (1/2) log[(1 - r^2)/(1 - (xi'(q)/xi'(p))^2)] - Q_2/2 + u^2 + ghat^2. Q_2 는 여섯 범함수 (두 점의 값, 지름 미분, 접선 미분) 의 자료의 이차형식.
- (F2) c(h, lambda) = 0 ([E] formula.tex:18 prop:source, criterion.tex:35), 즉 1 + 2 Theta_v(lambda) + log(p/xi'(p)) = u^2 + ghat^2. lambda = 1/t + v t 이고 t sqrt(v) < 1 (c3.tex:47) 이므로 Theta_v(lambda) = v t^2/2 - log t.
- (F3) c3.tex:39, 43-47 (lem:c3-data (a), (b)): b^j p^(b-j') <= e^(-R/2) (j <= 10), t, b_0, u_° 는 유계이고 (a, rho) 에만 의존하는 양의 극한 (t_a, b_a, E_0(a)) 에서 O(eps) 안, w -> w_a < 1.
- (F4) c1.tex:114, 131 (lem:c1-margin, (c1-c1)): 0 <= r < 1 에서 Q_a^{u_°}(r) <= -c_1 r^2, a 가 짝수면 Q_a^u 는 짝함수. (Subag 보조정리 7 에 기댄다. c1.tex:97, 106.)
- (F5) c1.tex:191 (lem:c1-zero): |q| <= p/2 에서 |L1(q) - Q_a^{u_°}(q/p)| <= C b^3 p^(b-a) q^2. 홀짝과 무관 (c1.tex:249 의 마지막 문장, 증명도 홀짝을 쓰지 않는다).

(F2) 와 (F1) 은 이 폴더의 계산으로도 확인했다: 닫힌 꼴 (2.4) 와 [E] 의 정의 K (identities.py:25) 의 차가 1e-52 (t1_out.txt), (5.1) 의 잔차 1e-52 (t3_out.txt).

## 2. 수치 정찰 (과제 2)

스크립트 t2_scan.py, 결과 t2_out.txt (187행), 요약 t2_summary.txt. 각 (a, b, rho, n) 에서 x = -q/p 고른 격자 399점, sg 의 로그 격자 (0.2 부터 1e-4 p^(b-a) 까지 십진 자리마다 12점),
띠 [tt_*/30, 30 tt_*] 로그 격자 241점, 황금 분할. n 은 T = 0 끝 (이분법), .8, .95, .999 (T > 0 이고 n < 1 인 것만. 5개 조합은 구간 밖이라 건너뜀).

| a | b | 조합 수 | 양수 점 | max_{x>=1/2} L1 x b^2 의 범위 | max_{x<=1/2} L1/q^2 |
|---|---|---|---|---|---|
| 4 | 641 | 15 | 0 | -2.339 ~ -1.733 | <= -.156 |
| 4 | 2561 | 16 | 0 | -1.950 ~ -1.747 | <= -.155 |
| 4 | 10241 | 16 | 0 | -1.7528 ~ -1.7502 | <= -.154 |
| 4 | 40961 | 16 | 0 | -1.75103 (전부) | <= -.154 |
| 6 | 641 | 15 | 0 | -16.68 ~ -12.21 | <= -.396 |
| 6 | 2561 | 16 | 0 | -15.77 ~ -12.39 | <= -.393 |
| 6 | 10241 | 16 | 0 | -12.72 ~ -12.43 | <= -.392 |
| 6 | 40961 | 16 | 0 | -12.4434 ~ -12.4429 | <= -.392 |
| 8 | 641 | 14 | 0 | -51.19 ~ -37.48 | <= -.505 |
| 8 | 2561 | 15 | 0 | -51.25 ~ -38.25 | <= -.502 |
| 8 | 10241 | 16 | 0 | -41.30 ~ -38.46 | <= -.501 |
| 8 | 40961 | 16 | 0 | -38.531 ~ -38.508 | <= -.500 |

읽는 법 (직접 확인한 것):
- 부호: 187개 조합 모두 양수 0개. x >= 1/2 의 최댓값은 언제나 띠 안에 있다.
- 최악 위치: tt = sg/p^(b-a) 가 tt_* = 4 rho t^2 p^(a-2)/(1 - V t^2) 근처 (예: (4, .6, 40961): 2.83668 대 2.83599). 즉 q + p = p tt_* p^(b-a)/2 (1+o(1)).
  1/b 축척으로는 b(q+p) 가 1.1 (b = 641, R = 3) 부터 6e-74 (b = 40961, rho = .8) 까지로, 1/b 축척이 아니다.
- 여유의 축척: max L1 x b^2 가 b 에 따라 수렴한다. 극한은 -(1 - w_a)(b_a/t_a)^2/4 로 a 에만 의존: a = 4: -1.751, a = 6: -12.44, a = 8: -38.5 (rho, n 과 무관. 표의 마지막 b 에서 네 rho 가 같은 값).
- R 이 작은 곳 (b = 641, rho = .2, R = 3 ~ 6) 에서는 p^(b-a) 가 1e-2 정도라 극한식과 30% 까지 다르지만 부호는 같다. 모든 조합에서 max L1 <= sup_K G (t2_summary 마지막 열 <= 0, 출력 여섯 자리 안에서).
- t1_out.txt: lemDC/s8c_out.txt 의 네 값 (-4.26098e-6, -2.6633e-7, ...) 을 독립 구현으로 재현.

## 3. 정확한 닫힌 꼴

**명제 1.** a 짝수, b 홀수, q = -p x, 0 < x < 1, sg = 1 - x^2. 그러면

    L1(q) = (1/2) log[ sg/(1 - vr^2) ] + u^2 x^a/(1 + x^a) - ghat^2 x^b/(1 - x^b) - sg m^2/(2 W),        (2.4)

    vr = (x^(a-1) - pi x^(b-1))/(1 + pi)  (= -xi'(q)/xi'(p)),
    m = m_g - m_a,   m_a = a x^(a-1) H_a/(1 + x^a),   m_g = b x^(b-1) H_g/(1 - x^b),
    W = W_a + W_g,   W_a = (al a p^a/2) D_2(x)/(1 + x^a),   D_2 = 1 - x^(2a-2) + (a-1) x^(a-2) sg   (c1.tex:44),
    W_g = (rho p^b/2) [ 1 + x^b - (b-1) x^(b-2) sg - b x^(2b-2) sg/(1 - x^b) ].

증명. xi'(q) = -A_p x^(a-1) + rho p^(b-1) x^(b-1) (a-1 홀수, b-1 짝수) 이므로 로그 항은 (F1) 그대로다. Q_2 를 구한다.
z'' = -z' 로 두면 z . z'' = p x. 2 eta = th in (0, pi/2), cos th = x, sin th = s = sqrt(sg) 로 두고 스팬의 좌표를 z = sqrt(p)(cos eta, -sin eta), z'' = sqrt(p)(cos eta, sin eta) 로 잡는다.
ph_a(vt) = f_a(sqrt(p)(cos vt, sin vt)), ph_g 도 같게. N 배 공분산은 C_a(d) = al p^a cos^a d, C_g(d) = (rho/b) p^b cos^b d, 둘은 독립.
f_a 는 짝, g 는 홀이므로 f_a(z') = ph_a(eta), g(z') = -ph_g(eta), 그리고 z' 에서의 접선 미분은 (부호와 1/sqrt(p) 를 빼고) ph_a'(eta) - ph_g'(eta), z 에서는 ph_a'(-eta) + ph_g'(-eta).
오일러 관계로 (값, 지름 미분) 은 (f_a, g) 와 동치이므로 (c3.tex:303-307) 여섯 범함수와 자료는

    Y = ( ph_a(-eta), ph_a(eta), ph_g(-eta), -ph_g(eta), ph_a'(-eta) + ph_g'(-eta), ph_a'(eta) - ph_g'(eta) ),   d = (H_a, H_a, H_g, H_g, 0, 0).

변환 T: (f_a, g) -> (f_a o S, -g o S), S(x_1, x_2) = (x_1, -x_2), 는 (f_a, g) 의 법칙을 보존한다. T 아래 ph_a(vt) -> ph_a(-vt), ph_g(vt) -> -ph_g(-vt), ph_a'(vt) -> -ph_a'(-vt), ph_g'(vt) -> ph_g'(-vt),
따라서 Y_1 <-> Y_2, Y_3 <-> Y_4, Y_5 -> -Y_6, Y_6 -> -Y_5. T-홀 조합 Y_1 - Y_2, Y_3 - Y_4, Y_5 + Y_6 은 T-짝 조합과 무상관이고 자료가 0 이다. 그래서 Q_2 는 T-짝 조합

    S_a = (Y_1 + Y_2)/2  [H_a],   D = (Y_3 + Y_4)/2 = (ph_g(-eta) - ph_g(eta))/2  [H_g],   X = (Y_6 - Y_5)/2 = D_a' - S_g'  [0]

(D_a' = (ph_a'(eta) - ph_a'(-eta))/2, S_g' = (ph_g'(eta) + ph_g'(-eta))/2) 의 3x3 이차형식이다. Cov(ph(s), ph'(s')) = -C'(s-s'), Cov(ph'(s), ph'(s')) = -C''(s-s') 로

    Var S_a = (C_a(0) + C_a(th))/2 = al p^a (1 + x^a)/2,          Var D = (C_g(0) - C_g(th))/2 = (rho/b) p^b (1 - x^b)/2,     Cov(S_a, D) = 0,
    Cov(S_a, X) = C_a'(th)/2 = -(al a/2) p^a x^(a-1) s,            Cov(D, X) = -C_g'(th)/2 = (rho/2) p^b x^(b-1) s,
    Var X = (C_a''(th) - C_a''(0))/2 - (C_g''(0) + C_g''(th))/2
          = (al a p^a/2)[(a-1) x^(a-2) sg + 1 - x^a] + (rho p^b/2)[1 + x^b - (b-1) x^(b-2) sg].

S_a = H_a, D = H_g 가 주어졌을 때 X 의 조건부 평균은 s (m_g - m_a) = s m, 조건부 분산은
Var X - Cov(S_a,X)^2/Var S_a - Cov(D,X)^2/Var D = W_a + W_g. 여기서 W_a = (al a p^a/2)[D_1 - a x^(2a-2) sg/(1+x^a)] = (al a p^a/2) D_2/(1+x^a)
((1+x^a) D_1 - a x^(2a-2) sg = D_2, c1.tex:70-73 의 항등식). 그러므로

    Q_2 = 2 u^2/(1 + x^a) + 2 ghat^2/(1 - x^b) + sg m^2/W.

(F1) 에 넣으면 (2.4). 끝.

수치 확인: t1_check.py. 다섯 자료, sg = .99 부터 .01 p^(b-a) 까지 10점에서 (2.4) 와 정의 K 의 상대차 최대 3.5e-52 ~ 1.9e-51 (t1_out.txt).
rho = 0 꼴 확인: g 항을 지우면 (2.4) 는 (1/2) log(sg/(1-x^(2a-2))) + u^2 x^a/(1+x^a) - sg m_a^2/(2 W_a) = Q_a^u(x) (아래 (3.1)).

**보조정리 2 (기초 부등식).** 0 < x < 1, pi < 1.
- (a) 0 < vr <= x^(a-1).
- (b) 0 <= W_g <= rho p^b, 그리고 W_g <= (3 pi_0^2/16) rho b p^b sg <= 2 rho b p^b sg (pi_0 = 3.14159...).
- (c) sg <= D_2 <= 2(a-1) sg.
- (d) (2 H_g/sg)(1 - 2 b sg) <= m_g <= 2 H_g/sg, 그리고 x^b/(1 - x^b) >= (2/(b sg))(1 - 2 b sg).
- (e) (a H_a/2)(1 - (a-1) sg) <= m_a <= a H_a/2 (H_a > 0).
- (f) (1/2) log(sg/(1-x^(2a-2))) + u^2 x^a/(1+x^a) - sg m_a^2/(2 W_a) = Q_a^u(x).

증명. (a) x^(a-1) > x^(b-1) > pi x^(b-1), 그리고 x^(a-1) - pi x^(b-1) <= (1+pi) x^(a-1).
(b) W_g 는 조건부 분산이라 >= 0 이고 Var S_g' = (rho p^b/2)[1 + x^b - (b-1)x^(b-2) sg] <= rho p^b 이하.
또 W_g <= N Var(S_g' + D/eta). S_g' + D/eta = (1/(2 eta)) int_{-eta}^{eta} [ (ph_g'(eta) + ph_g'(-eta))/2 - ph_g'(tau) ] d tau 이고
대괄호 = (1/2) int_tau^eta ph_g'' - (1/2) int_{-eta}^tau ph_g'' 의 L2 노름은 eta sqrt(Var ph_g'') 이하. N Var ph_g'' = C_g''''(0) = (rho/b) p^b (3 b^2 - 2 b) <= 3 rho b p^b (c1.tex:156 과 같은 계산),
eta = th/2 <= (pi_0/4) sin th 이므로 eta^2 <= pi_0^2 sg/16.
(c) D_2/sg = (1 + x^2 + ... + x^(2a-4)) + (a-1) x^(a-2), a-1 개의 항이 각각 1 이하.
(d) 1 - x^b = (1-x)(1 + ... + x^(b-1)) 은 b x^(b-1)(1-x) 이상, b(1-x) 이하. 1/(1-x) = (1+x)/sg <= 2/sg 로 위쪽.
아래쪽: b x^(b-1)/(1-x^b) >= x^(b-1)(1+x)/sg, x^(b-1) >= 1 - (b-1)(1-x) >= 1 - b sg (1-x <= sg), 1 + x >= 2 - sg. (1 - b sg)(1 - sg/2) >= 1 - 2 b sg. x^b/(1-x^b) 도 같다.
(e) x^(a-1)/(1+x^a) 는 증가 (미분의 분자 x^(a-2)(a - 1 - x^a) > 0) 이고 x = 1 에서 1/2. 아래쪽: >= x^(a-1)/2 >= x^(2a-2)/2 = (1-sg)^(a-1)/2 >= (1 - (a-1) sg)/2.
(f) sg m_a^2/(2 W_a) = a x^(2a-2) sg u^2/((1+x^a) D_2), x^a D_2 - a x^(2a-2) sg = (1 + x^a)(x^a - x^(2a-2)) 이므로 u^2 x^a/(1+x^a) - (그 항) = u^2 (x^a - x^(2a-2))/D_2 = u^2 g_0(x) (c1.tex:44, 50). 끝.

## 4. 띠 밖

**보조정리 3.** 0 < x < 1 전체에서

    L1(q) <= Q_a^u(x) + C_1/sg,     C_1 = 4 rho a u^2 p^(b-a)/(1-rho) + 4 H_a H_g/(al p^a)  <= C p^(b-a).        (3.1)

증명. (2.4) 에서: 2(a) 로 1 - vr^2 >= 1 - x^(2a-2), ghat 항은 <= 0. m^2 >= m_a^2 - 2 m_a m_g 이므로
-sg m^2/(2W) <= -sg m_a^2/(2W) + sg m_a m_g/W. 둘째 항: W >= W_a >= al a p^a sg/4 (2(c)), m_a <= a H_a/2, m_g <= 2 H_g/sg 이므로 <= 4 H_a H_g/(al p^a sg).
첫째 항: -sg m_a^2/(2W) = -sg m_a^2/(2 W_a) + sg m_a^2 W_g/(2 W_a W) <= -sg m_a^2/(2 W_a) + [sg m_a^2/(2 W_a)] (W_g/W_a),
대괄호 = a x^(2a-2) sg u^2/((1+x^a) D_2) <= a u^2, W_g/W_a <= 4 rho p^(b-a)/((1-rho) sg) (2(b), (c), al a = 1-rho). 2(f) 로 끝.

(수치: t3_out.txt 의 L3 열. 일곱 자료, 격자 700점에서 L1 - Q - C_1/sg 의 최댓값이 모두 음수.)

따름: K_0 := 8 C_1/(c_1 p^(b-a)) (유계) 로 두면, x >= 1/2 이고 sg >= K_0 p^(b-a) 인 곳에서 (F4) 로 L1 <= -c_1/4 + c_1/8 = -c_1/8.

## 5. 띠 안

**보조정리 4.** 2 b sg + 2 pi <= 1/2 이면

    L1(q) <= Ghat(K) + E_4,     Ghat(K) = -(1/2) log(a-1) + u^2/2 - (1/2) log(1 + K/(V t')) - K t'/2 - (K - lam_a)^2/(4V),        (4.1)
    E_4 = 4 b H_g t'/p + 2 b sg + 2 pi + [ dl_W (K - lam_a)^2 + 2 e_m |K - lam_a| ]/(4V),
    dl_W = a sg/2 + 4 rho b p^(b-2)/V,     e_m = 8 b H_g/p + (a-1) sg lam_a.

증명. (2.4) 의 네 항을 차례로.
(i) u^2 x^a/(1+x^a) <= u^2/2.
(ii) 2(d) 로 -ghat^2 x^b/(1-x^b) <= -(2 H_g^2/(rho p^b sg))(1 - 2 b sg). 2 H_g^2/(rho p^b sg) = (pK/2)(t'/p) = K t'/2 이고 K t' b sg = 4 b H_g t'/p.
(iii) 1 - vr = [1 - x^(a-1) + pi(1 + x^(b-1))]/(1+pi). 1 - x^(a-1) = (1-x)(1 + ... + x^(a-2)) >= (sg/2)(a-1) x^(a-2) >= ((a-1) sg/2)(1 - b sg) (x^(a-2) >= (1-sg)^(a-2) >= 1 - (a-2) sg, a - 2 <= b),
1 + x^(b-1) >= 2 - (b-1)(1-x) >= 2(1 - b sg). 그래서 1 - vr >= [(a-1) sg/2 + 2 pi](1 - b sg)/(1+pi).
1 - vr <= 1 - x^(a-1) + 2 pi <= (a-1) sg + 2 pi 이므로 1 + vr >= 2(1 - b sg - pi). 곱하면 1 - vr^2 >= [(a-1) sg + 4 pi](1 - 2 b sg - 2 pi).
4 pi/sg = (a-1) K/(V t') (정의에서 바로: 4 rho p^(b-a)/((1-rho) sg) = K p rho p^(b-a)/((1-rho) H_g) = K/((1-rho) p^(a-2) t')). -log(1-y) <= 2y (y <= 1/2) 로
(1/2) log(sg/(1 - vr^2)) <= -(1/2) log(a-1) - (1/2) log(1 + K/(V t')) + 2 b sg + 2 pi.
(iv) 2(c), (b) 와 1/(1+x^a) <= (1/2)(1 + a sg/2) (x^a >= 1 - a sg/2) 로 W <= (V p^2 sg/2)(1 + dl_W) (al a (a-1) p^a = V p^2).
2(d), (e) 로 m_g = (pK/2)(1 - e_g), 0 <= e_g <= 2 b sg, m_a = (p lam_a/2)(1 - e_a), 0 <= e_a <= (a-1) sg. 그래서 m = (p/2)(K - lam_a + e), |e| <= 2 b sg K + (a-1) sg lam_a = e_m (sg K = 4 H_g/p).
sg m^2/(2W) >= [(K - lam_a)^2 - 2 e_m |K - lam_a|]/(4V (1 + dl_W)) >= [(K - lam_a)^2 (1 - dl_W) - 2 e_m |K - lam_a|]/(4V). 끝.

(수치: t3_out.txt 의 L4 열. 띠의 위아래 여섯 자리씩 (tt = 1e-6 ~ 1e6, 가정을 만족하는 점) 에서 L1 - Ghat - E_4 <= 0.)

**보조정리 5 (상수의 항등식).** 모형 함수를

    Phi(K, tau) = -(1/2) log(V t^2) + 1/2 + V t^2/2 - (1/2) log(1 + K/(V tau)) - K tau/2 - (K - lam_0)^2/(4V)        (4.3)

로 두면 Ghat(K) = Phi(K, t') + ka_0 + (lam_a - lam_0)(2K - lam_0 - lam_a)/(4V),

    ka_0 = -(1/2) log(1 + pi) + (v - V) t^2/2 - ghat^2/2 <= rho (b-1) p^(b-2) t^2/2,     lam_a - lam_0 = -rho p^(b-2) t - rho p^(b-1) b_0.        (5.1)

증명. 상수의 차는 ka_0 = -(1/2) log(a-1) + u^2/2 + (1/2) log(V t^2) - 1/2 - V t^2/2. (F2) 로 u^2 = 1 + v t^2 - 2 log t + log(p/xi'(p)) - ghat^2 를 넣으면
ka_0 = (1/2) log(p V/((a-1) xi'(p))) + (v - V) t^2/2 - ghat^2/2, 그리고 p V/(a-1) = A_p, xi'(p) = A_p (1 + pi).
lam_a = lambda - b H_g/p = lam_0 + (v - V) t - b H_g/p, v - V = rho (b-1) p^(b-2), b H_g/p = rho p^(b-1) b_0 + rho b p^(b-2) t. 끝. (수치: t3_out.txt 의 L5 열, 잔차 1e-52.)

**보조정리 6 (모형 함수).** V > 0, t > 0, w = V t^2 < 1. K >= 0, t <= tau < 1/sqrt(V) 에서:
- (a) Phi_K(K, tau) = -P_tau(K)/(2V (V tau + K)), P_tau(K) = K^2 + K (2 V tau - lam_0) + V (tau - t)(V tau - 1/t).
  tau = t 이면 P_t(K) = K (K - K_*), 따라서 Phi(., t) 는 [0, K_*] 에서 증가, 그 뒤 감소, 최댓값 Phi(K_*, t) = 0.
  (Phi(0, t) = -(1/2) log w - (1 - w^2)/(4w) < 0 은 띠 밖 극한 Q_a(1-) 에 해당한다.)
- (b) t < tau < 1/sqrt(V) 이면 P_tau(0) < 0 이라 P_tau 의 양근 K_+(tau) 가 하나뿐이고 Phi(., tau) 는 [0, K_+] 에서 증가, 그 뒤 감소. M(tau) := sup_{K>=0} Phi(K, tau) = Phi(K_+(tau), tau).
- (c) Phi_tau(K, tau) = K [1 - tau (V tau + K)]/(2 tau (V tau + K)). K_1(tau) = 1/tau - V tau 에서 Phi_K(K_1, tau) = ((tau - t)/2)(1/(V t tau) - 1) > 0, 따라서 K_1 < K_+ 이고
  M'(tau) = Phi_tau(K_+(tau), tau) < 0. M 은 [t, 1/sqrt(V)) 에서 순감소, M(t) = 0.
- (d) 0 <= e <= (1-w)/4 이면 M(t(1+e)) <= -(49/3200)(1-w)^2 e^2. (참값은 -(1-w) e^2/4 + O(e^3).)

증명. (a) Phi_K = -1/(2(V tau + K)) - tau/2 - (K - lam_0)/(2V), 통분하면 분자가 -[V + V tau (V tau + K) + (K - lam_0)(V tau + K)] = -P_tau(K) (1 + V tau^2 - lam_0 tau = (tau - t)(V tau - 1/t)).
tau = t 이면 2Vt - lam_0 = -K_*. 값: Phi(K_*, t) = -(1/2) log w + 1/2 + w/2 - (1/2) log(1/w) - (1-w)/2 - (2Vt)^2/(4V) = 0 (V t + K_* = 1/t, lam_0 - K_* = 2 V t).
(b) V tau < V/sqrt(V) = sqrt(V) < 1/t 이므로 P_tau(0) < 0. 최고차 계수 1 인 이차식이라 근이 K_- < 0 < K_+, (K_-, K_+) 에서 P < 0, 즉 Phi_K > 0.
(c) Phi_tau: d/dtau[-(1/2) log(V tau + K) + (1/2) log(V tau)] - K/2 = K/(2 tau (V tau + K)) - K/2. K = K_1 에서 V tau + K_1 = 1/tau 이므로
Phi_K = -tau - (1/tau - V tau - 1/t - V t)/(2V) = (t - tau)/2 + (tau - t)/(2 V t tau). V t tau < 1 (tau < 1/sqrt(V) < 1/(V t)) 이므로 양수, 따라서 K_1 < K_+ 이고 tau (V tau + K_+) > 1.
K_+ 는 단순근 (P_tau'(K_+) = K_+ - K_- > 0) 이라 C^1 이고 Phi_K(K_+, tau) = 0 이므로 M' = Phi_tau(K_+, tau) < 0.
(d) y := s (V s + K_+(s)) - 1 = s (K_+ - K_1) 로 두면 -M'(s) = K_+ y/(2(1+y)). P_s(lam_0) = V(1 + V s^2 + lam_0 s) > 0 이고 lam_0 > 0 > K_- 이므로 K_+ < lam_0.
P_s(K_1) = -2V (1/s) Phi_K(K_1, s) = -(s-t)(1 - V t s)/(t s^2), 그리고 0 - P_s(K_1) = (K_+ - K_1)(K_+ + K_1 + 2 V s - lam_0), 둘째 인자는 양수이고 K_1 + 2Vs = 1/s + V s 미만.
그래서 y > y_0 := (s-t)(1 - V t s)/(t (1 + V s^2)). t <= s <= t(1+e_0), e_0 = (1-w)/4 <= 1/4 에서 V t s <= V s^2 <= w (1 + (9/16)(1-w)) <= w + (9/16)(1-w), 즉 1 - V s^2 >= (7/16)(1-w)
(이 범위는 s < 1/sqrt(V) 안이다: 1 + (1-w)/4 < w^(-1/2)). 1 + V s^2 <= 2 이므로 y_0 >= (7/32)(1-w)(s-t)/t, y_0 <= (s-t)/t <= 1/4 이므로 y/(1+y) >= y_0/(1+y_0) >= (4/5) y_0.
K_+ > K_1 = (1 - V s^2)/s >= (7/20)(1-w)/t. 곱하면 -M'(s) >= (49/1600)(1-w)^2 (s-t)/t^2. 적분. 끝.

(수치: t3_out.txt 아래쪽. w = .05 ~ .98 에서 Phi(K_*, t) = 0 (1e-41), M 감소, 격자에서 Phi > M 인 점 0, M(t(1+e))/(-(1-w) e^2/4) 는 e = 1e-4 에서 .9997 이상.
e 가 1/sqrt(w) - 1 을 넘으면 (w = .98, e = .05) 정의역 밖이다.)

**보조정리 7 (띠의 결론).** sg <= K_0 p^(b-a) 이고 b K_0 p^(b-a) 가 충분히 작으면

    L1(q) <= max( -1,  M(t') + C_4 b p^(b-a) )  <=  -(49/3200)(1-w)^2 em^2 + C_4 b p^(b-a),

C_4 는 (a, rho), K_0 와 t, 1/t, b_0, u, 1/(1-w) 의 한계에만 의존한다 (em <= (1-w)/4 일 때).

증명. 보조정리 4, 5. E_4 의 항들: 4 b H_g t'/p <= C b p^b. 2 b sg + 2 pi <= C (1 + K_0) b p^(b-a). (a sg/2)(K - lam_a)^2 <= a sg (K^2 + lam_a^2) = (4 a H_g/p) K + a sg lam_a^2 <= C p^b K + C K_0 p^(b-a),
(4 rho b p^(b-2)/V)(K - lam_a)^2 <= C b p^b (1+K)^2, e_m |K - lam_a| <= C (b p^b + K_0 p^(b-a))(1+K). (5.1) 의 두 항은 <= C b p^(b-2)(1+K).
합쳐서 L1 <= Phi(K, t') + ep (1+K)^2, ep <= C (1 + K_0) b p^(b-a).
Phi(K, tau) <= c_w - (K - lam_0)^2/(4V), c_w = -(1/2) log w + 1/2 + w/2 (K 에 관한 음의 두 항을 버림). (1+K)^2 <= 2 (1 + lam_0)^2 + 2 (K - lam_0)^2 이므로 2 ep <= 1/(8V), 2 ep (1+lam_0)^2 <= 1 이면
Phi + ep (1+K)^2 <= c_w + 1 - (K - lam_0)^2/(8V). |K - lam_0| >= K_2 := sqrt(8V (c_w + 2)) 이면 <= -1. |K - lam_0| <= K_2 이면 Phi <= M(t') (보조정리 6(b)) 이고 ep (1+K)^2 <= ep (1 + lam_0 + K_2)^2.
마지막 부등식은 6(d). 끝.

## 6. 결론

**명제 P (a 짝수, b 홀수의 (C1)).** a >= 4 짝수, 0 < rho < 1, delta > 0. eps_* 가 작고 b_* 가 크면, 모든 홀수 b >= b_* 와 p in I_b 에서 (a, rho) 에만 의존하는 c > 0 이 있어

    L1(q) <= -c q^2                (-p/2 <= q < p),
    L1(q) <= -c min(1, b^-2)       (-p < q <= -p/2).

특히 0 < |q| < p 에서 L1(q) < 0, 즉 [E] 의 (C1) (criterion.tex:9) 이 성립한다. 띠의 최댓값은 -((1-w)/4) em^2 (1 + o(1)), em = p b_0/(b t), 이므로 "L1 <= -c q^2 가 b 에 고르게" 는 거짓이고 b^-2 가 맞는 크기다.

증명. 0 <= q < p 와 |q| <= p/2 는 원고 그대로다 (c1.tex:136 lem:c1-ends (a), (F5), (F4). 둘 다 홀짝을 쓰지 않는다. c1.tex:228-236).
-p < q <= -p/2, 즉 x >= 1/2: (F3) 으로 상수들이 고르고 b^3 p^(b-a) <= e^(-R/2), R >= R_0. K_0 = 8 C_1/(c_1 p^(b-a)) 는 유계.
sg >= K_0 p^(b-a) 이면 4절의 따름으로 L1 <= -c_1/8. sg <= K_0 p^(b-a) 이면 b sg <= K_0 e^(-R/2) 로 보조정리 4, 7 의 가정이 성립하고 (R_0 가 크면),
w <= v t^2 = w_a + O(eps) 로 1 - w >= (1 - w_a)/2, em = p b_0/(b t) >= c/b (b_0 -> b_a > 0, t -> t_a) 이고 em <= C/b <= (1-w)/4. 보조정리 7 로
L1 <= -c'/b^2 + C_4 e^(-R/2)/b^2 <= -c'/(2 b^2). 끝.

주: [E] 의 판정법은 홀짝이 다른 경우를 이미 허용한다 (criterion.tex:20 "not both odd", criterion.tex:66 "If the degrees have different parity, ... the volume factor tends to -infinity").
(2.4) 에서도 sg -> 0 이면 L1 -> -무한대 (세 항이 모두 -무한대 쪽).

## 7. 이 증명이 기대는 것과 남은 일

기대는 것 (새 틈 아님, 원고의 (C1) 이 이미 기대는 것과 같다):
1. (F1) L1 의 식과 (F2) c = 0: [E] 명제 3.2 와 c1.tex 의 유도. 수치로는 정의와 1e-52 일치.
2. (F4): Subag 보조정리 7 (컴퓨터 확인 포함, c1.tex:106 Remark). 단 띠 안 (보조정리 4 ~ 7) 은 Subag 을 쓰지 않는다. 띠 밖 x >= 1/2 에서만 쓴다.
3. (F5): lem:c1-zero. (F3): lem:c3-data.

직접 확인한 것: 명제 1 의 유도 (손 계산) 와 수치 일치, 보조정리 3, 4, 5 의 부등식을 명시 상수로 수치 점검 (위반 0), 보조정리 6 의 손 계산과 격자 점검, 2절의 187개 조합.
확인하지 않은 것 (추정 또는 미확인):
- 독립 심사 없음. 보조정리 2 ~ 7 의 부등식은 내가 한 번 쓰고 수치로 본 것뿐이다. 수치 점검은 식의 오타를 잡는 용도이고 증명이 아니다.
- 상수 c, b_* 는 명시하지 않았다 (원고의 다른 부분과 같다). 6(d) 의 49/3200 은 날카롭지 않다.
- [E] 의 Kac-Rice 보조정리 (lem:KR) 가 지수적으로 가까운 두 점 (z' 가 -z 에서 p^((b-a)/2) 거리) 에서도 그대로 쓰이는지는 [E] 쪽 문제이고 여기서 보지 않았다. (C1) 은 함수 L1 에 관한 조건이라 이 문서의 범위 밖이다.
- 선행 확인 (이 띠의 분석이 문헌에 있는지) 은 하지 않았다.
- R 이 작은 영역 (b = 641, rho = .2) 은 명제의 범위 (b >= b_*) 밖일 수 있다. 수치로는 거기서도 성립한다.

원고에 반영한다면 (제안, 고치지 않았음): Proposition prop:c1 의 가정에 (a 짝수, b 홀수) 를 더하되 결론을 "L1 <= -c min(q^2, b^-2)" 로 바꾸고, Remark rem:c1-parity 의 "we have no proof" 와 "heuristic" 을 명제 1, 보조정리 3 ~ 7 로 바꾼다. MAIN.md 한계 3 도 같이.

## 8. 파일과 재현

폴더: x1_parity/
(scratchpad 는 재부팅 때 지워질 수 있다. 남기려면 research/33-family 아래로 옮겨야 한다.)

- PARITY.md: 이 문서.
- x1lib.py: 공통 (자료, 닫힌 꼴 L1, 정의로 계산하는 L1def, 극한 함수 G, 이분법). 32-energy-exponent/check/identities.py 를 읽기 전용으로 불러 쓴다.
- t1_check.py, t1_out.txt: 닫힌 꼴 대 정의, 띠 최댓값을 lemDC/s8c_out.txt 와 대조. 0.3초.
- t2_scan.py, t2_out.txt, t2_summary.txt: 2절의 훑기. (a, b) 하나에 3 ~ 7초.
- t3_lemmas.py, t3_out.txt: 보조정리 3 ~ 6 의 수치 점검. 23초.

재현 (폴더 안에서):

    PY=~/Projects/mdo/.venv/bin/python
    $PY -W ignore t1_check.py
    for a in 4 6 8; do for b in 641 2561 10241 40961; do $PY -W ignore t2_scan.py $a $b .2 .5 .6 .8; done; done
    $PY -W ignore t3_lemmas.py
