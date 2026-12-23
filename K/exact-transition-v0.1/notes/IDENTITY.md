# 항등식: 두 줄 사슬의 하한의 극한 = D (2026-12-22, 초안)

지위: AI 가 쓴 초안. 독립 심사 전. 아래 명제는 가정 (S), (V) 아래의 유한 차원 대수이고, 각 등식은 identity_check.py 로 검산했다.
기호는 EXACT.md 를 따른다. A = xi'(1), mu = sum_k k y_k, pv = A - xi'(r). 합 sum 은 차수 k 에 대한 것이다.

## 1. 범함수 G
변수 X = (lam_k, rho0, sig0, rho, sig, tau). 고정값 q, r.
  Delta = [[1-r, rho0-rho], [., sig0-sig]],  C = [[r-q^2, rho-q tau], [., sig-tau^2]]
  K(x,p,z) = sum c_k [lam_k^2 x^k + 2 lam_k k x^{k-1} p + k(k-1) x^{k-2} p^2 + k x^{k-1} z]
             - (al^2 (x-q^2) + 2 al be (p-q tau) + be^2 (z-tau^2))/A
  al = sum c_k (lam_k k q^{k-1} + k(k-1) q^{k-2} tau),  be = xi'(q)
  G = (1/2) log(-A det Delta) + (1/2) tr(Delta^{-1} C) + 1/2 + (1/2)[K(1,rho0,sig0) - K(r,rho,sig)]
      + sum y_k (lam_k q^k + k q^{k-1} tau) - sum lam_k y_k - mu rho0 + sum y_k^2/(2c_k).
뜻: 각 이웃 v_a 의 조건 F_k(v_a) = y_k, grad F(v_a) = mu v_a 에 승수 lam_k, s_a 를 붙인 복제 대칭 자유에너지의 n -> 0 항.
rho0 = v_a.s_a, sig0 = |s_a|^2, rho = v_a.s_b, sig = s_a.s_b, tau = u.s_a. 승수는 허수 방향으로 적분하므로 sig0 - sig < 0, det Delta < 0 이다.

## 2. 가정
(S) r = q 에서 X 에 대한 G 의 정류점 X* 가 있고, 거기서 dG/dr = 0 이며 det Delta < 0 이다.
(V) 아래 계수의 두 줄 사슬에서 (r_i, rho_i, sig_i) -> (q, rho*, sig*) 이고, 극한에서 승수 방정식 J s = R 의 해가 유일하다(J 의 하한이 n 에 균등).

계수: (m_e, nu_e)^T = Delta* (h1, h2)^T, h1 = sum(lam*_k W_k + H_k), h2 = sum W_k. 즉
  a_k = (1-q) lam_k + (rho0-rho), b_k = 1-q, c_k = (rho0-rho) lam_k + (sig0-sig), d_k = rho0-rho, tau = tau*.

## 3. 명제
(S), (V) 아래에서
  (i) lim low_n(q;E) = G(X*),  (ii) 쌍 지수의 t = 0 에서의 기울기의 극한 = 0.

### 증명
V_k = [[lam_k, 1], [1, 0]], b = 1-r, psi 는 psi sqrt(1-r) = rho0-rho 로 정의하고 w = sqrt(1-r) 라 둔다.

(1) 점화식의 고정점. 교차 겹침을 행렬 X = [[r,rho],[rho,sig]], K'(X) 를 dK = tr(K' dX) 인 대칭행렬이라 하면 직접 미분으로
  K'(X) = sum k c_k V_k Lambda_k(X) V_k^T - (al,be)^T(al,be)/A.
Delta = S - X, C = X - U (S 는 자기 겹침, U 는 u 몫) 이므로 엔트로피 항의 X 미분은 (1/2) Delta^{-1} C Delta^{-1} 이다.
rho, sig 의 정류 조건과 dG/dr = 0 을 합치면
  C = Delta K'(X) Delta.  (*)
사슬의 겹침은 X_{i+1} = U + Delta [sum k c_k V_k Lambda_k(X_i) V_k^T - (al,be)^T(al,be)/A] Delta 를 따르므로(새 성분의 그람 행렬이 k c_k (Lambda_k(i)-Lambda_k(i-1)) 이고 u 단계의 g_k 의 공분산이 diag(k c_k) - kc kc^T/A) X* 는 고정점이다.

(2) 자기 겹침의 정류 조건. (*) 를 쓰면 S 미분은 Delta^{-1} + K'(S) - K'(X) - (0, mu 는 비대각) = 0 이다.
  sig0: (Delta^{-1})_22 = -pv. 따라서 det Delta = -(1-r)/pv, sig0 - sig = psi^2 - 1/pv.
  rho0: sum k c_k [lam_k (1-r^{k-1}) + (k-1)(rho0 - r^{k-2} rho)] + pv psi/w = mu.  (a)
  lam_k: c_k lam_k (1-r^k) + k c_k (rho0 - r^{k-1} rho) + q^k y_k - k c_k q^{k-1} S/A = y_k,  S = al(1-r) + be(rho0-rho).  (b)
  tau: pv tau - q pv psi/w + sum [k q^{k-1} y_k - k(k-1) c_k q^{k-2} S/A] = 0.  (c)

(3) 사슬 끝의 자료. 한 단계의 평균 갱신을 더하면(망원합) 극한에서
  F_k(m) = q^k y_k + k c_k [a_k r^{k-1} + b (k-1) r^{k-2} rho] - k c_k q^{k-1} S/A,
  grad F_k(m) = u [k q^{k-1} y_k - k(k-1) c_k q^{k-2} S/A] + (q^{k-1} g_k + sum_i W_k^i)
                + k(k-1) c_k [a_k r^{k-2} m + b((k-2) r^{k-3} rho m + r^{k-2} nu)].

(4) N_k 의 소거. D_i 를 (Y.m_i)^{k-1}, (k-1)(Y.m_i)^{k-2}(Y.nu_i) 의 Y = m 에서의 기울기를 행으로 하는 2행 행렬이라 하자. nu_i 의 증분은 그 전의 틀에 직교하므로 D_i nu 는 Lambda_k(i) 의 둘째 열이다. 따라서
  (k-1)^2 N_k nu = sum_i dD_i^T dLambda_i^{-1} dD_i nu = sum_i dD_i^T e_2 = (k-1)(k-2) r^{k-3} rho m + (k-1) r^{k-2} nu
(u 항은 첫 단계에서 뺀 몫과 상쇄). 특히 nu^T (k-1)^2 N_k nu = (Lambda_k)_22.

(5) s = (lam*, nu, psi) 가 J s = R 의 극한 해이다. 성분별로:
  값: (3) 의 F_k(m) 을 옮기면 (k-1) 항이 상쇄되어 (b) 가 된다.
  바깥 방향: w 로 나누면 (a) 이다.
  틀: (4) 로 N_k 를 없애고 (3) 을 넣으면 nu 의 추가 항이 b = 1-r 이라 상쇄되고, m 의 계수는 (a) 로 mu - pv psi/w 가 된다. 남는 식은
     pv nu = pv (psi/w) m - sum(q^{k-1} g_k + sum_i W_k^i) - u sum[k q^{k-1} y_k - k(k-1) c_k q^{k-2} S/A].
     u 에 직교하는 성분: nu_e = (psi/w) m_e - h2/pv. 이는 계수의 정의와 같다. (rho0-rho)/(1-r) = psi/w 이고 (sig0-sig) - psi^2 = -1/pv 이기 때문이다.
     u 성분: (c) 이다.
  (V) 의 유일성으로 승수는 이 s 로 수렴한다.

(6) 값. J s = R 이므로 low = (1/2) log((1-r)A/pv) + (1/2) s^T J s - s.R + sum y_k^2/(2c_k).
  첫 항은 (2) 로 (1/2) log(-A det Delta) 이다.
  s.R = sum lam_k y_k + mu rho0 - [sum lam_k F_k(m) + nu.sum grad F_k(m)] (rho + psi w = rho0), 그리고 (3) 에서
     sum lam_k F_k(m) + nu.sum grad F_k(m) = sum y_k (lam_k q^k + k q^{k-1} tau) + tr(K'(X) Delta).
  s^T J s 는 (4) 로 K 의 X 에서의 1차 테일러 나머지에서 sig0 의 허수 요동 몫(-1/pv)을 뺀 것이다:
     s^T J s = K(S) - K(X) - tr(K'(X) Delta) + 1.
  (*) 에서 tr(K'(X) Delta) = tr(Delta^{-1} C) 이다. 모두 더하면 low = G(X*). (i) 끝.

(7) 기울기. 쌍 지수의 t = 0 미분은 s 에 대한 J 의 비대각 블록의 미분이고, 값과 바깥 방향의 1차 항은 공개로 이미 빠져 있어 틀 성분만 남는다:
     dQ/dt(0) = (1-r) sum k c_k nu^T [(k-1) r^{k-2} I + (k-1)(k-2) r^{k-3} m m^T - (k-1)^2 N_k] nu = (1-r) sum k c_k [(Lambda_k)_22 - (Lambda_k)_22] = 0.  (ii) 끝.

## 4. G(X*) = D
D(q;E) 는 겹침이 모두 q 인 n 점의 지수의 n = 1 에서의 기울기이고, u 를 심으면 T(q,q) 와 같다. T 는 유한 n 의 가우스 지수를 n -> 0 으로 보낸 식(typical_neighbours.py)이고, 그 이차형식을 승수에 대한 정류값으로 쓰면 G 가 된다.
이 다시 쓰기는 형식적으로만 확인했고, 값은 아래 표처럼 1e-15 이내로 같다. 증명으로 쓰려면 유한 n 에서 승수 겹침에 대한 정류값이 이차형식과 같다는 것을 적어야 한다.
dG/dr = 0 은 q 가 D 의 정류점일 때 성립한다. 근거: 심은 점과 이웃이 교환 가능하면 n -> 0 에서 G_q : G_r = 1 : -1/2 이고 D' = G_q + G_r 이므로 D' = 0 이면 둘 다 0 이다. 수치로는 3e-9 이하이다. q 가 정류점이 아니면 (S) 가 깨지고 low < D 이다(C, q = .570 에서 확인).

## 5. 검산 (identity_check.py, 계수는 2절의 닫힌 식만 사용)
| 모형, E | G - D | n | F_k(m) 식 | N nu 식 | 승수 | low_n - D |
|---|---|---|---|---|---|---|
| C 1.64662 | -2e-16 | 200 | 1e-10 | 4e-12 | 3e-6 | -7.2e-13 |
| C 1.67632 | -8e-16 | 160 | 5e-9 | 8e-9 | 7e-8 | -3.2e-15 |
| B 1.59934 | -3e-17 | 260 | 7e-10 | 2e-11 | 2e-5 | -7.3e-11 |
| A 1.57529 | -1e-16 | 300 | 1e-8 | 2e-8 | 1e-4 | -1.2e-10 |
low 의 오차는 승수 오차의 제곱 크기이다(정류값이므로).
증명 (1), (6) 의 세 등식은 모형 C, E = 1.64932, n = 130 에서 따로 확인했다(identity_step6.py): (*) 5e-10, 선형항 1e-8, s^T J s 2e-8.

## 6. 이 명제가 말하지 않는 것
- (S) 의 정류점의 존재, (V) 의 수렴과 균등한 하한. 수치로만 보았다.
- 쌍 조건 Q(t) <= 0 (t != 0). 기울기 0 은 t = 0 에서의 필요조건일 뿐이다.
- 정리 G 의 나머지 가정과 아래쪽 절반.
따라서 "위쪽 문턱 = E_c" 는 아직 정리가 아니다.
