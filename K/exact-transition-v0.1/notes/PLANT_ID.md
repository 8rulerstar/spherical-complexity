# 항등식: 심은 1차 모멘트의 고정점 값 = G, 기울기 = 0 (2026-12-23)

지위: AI 가 쓴 증명. 독립 AI 심사 1회(결론 맞음, 필수 2건: Cov_u 의 상수항, J 의 영공간 증명과 k >= 3 가정. 아래에 반영, 반영본은 재심사 전). 사람 검토 없음. 이 문서가 증명하는 것은 가우스 조건화로 정의된 유한 차원 함수 R_pl 에 관한 대수이고, R_pl 이 실제 임계점 개수의 상한이 된다는 것(참 모형과의 비교, 스칼라 집중)은 다루지 않는다.
검산: plant_id.py, 출력 l1/plant/id_*.out. 기호는 IDENTITY.md 를 따른다.

## 1. 설정
차수 k 는 2 이상의 자연수이고 k >= 3 인 것이 적어도 하나 있다. c_k > 0. F_k 는 서로 독립인 중심 가우스 장, 공분산 c_k <x,y>^k (지수 스케일, N 은 뺀다). F = sum F_k, xi(t) = sum c_k t^k, A = xi'(1), mu = sum k y_k.
G, K, K'(X), Delta = S - X, C 는 IDENTITY.md 1절과 3절 (1). S = (1, rho0, sig0), X = (r, rho, sig) 를 대칭 2x2 행렬로도 쓴다.

가정 (S'): 0 < q^2 < r < 1, q != 0. G 의 (lam, rho0, sig0, rho, sig, tau) 에 대한 정류점이고 dG/dr = 0. det Delta < 0. C 는 양의 정부호.
r = q 일 필요는 없다.

벡터: |u| = 1, <m,u> = q, <nu,u> = tau, m_p = m - q u, nu_p = nu - tau u 의 그람 행렬이 C (따라서 m, nu 의 그람 행렬은 X). M = (m_p, nu_p). e 는 span(u,m,nu) 에 수직인 단위벡터.
함수: Lam_{x,s} = sum lam_k F_k(x) + <grad F(x), s>.
  <g_1, x> = Lam_{m,nu} 를 m 에 대해 x 방향으로 미분 = sum lam_k d_x F_k(m) + d_x d_nu F(m),  <g_2, x> = d_x F(m) (nu 에 대한 미분).

심은 자료 D (모두 중심 가우스 변수의 유한 개 또는 방향마다의 모임)
  D0: F_k(u) (모든 k), grad F(u) 의 모든 방향.
  D1: <g_1, x>, <g_2, x>, 모든 방향 x.
  D2: F_k(m), 그리고 x 가 span(u,m,nu) 안일 때 d_x F_k(u), d_x F_k(m), d_x d_nu F_k(m), 각 k.
Cov_u, Var_u 는 D0 를 조건으로 준 공분산. D0 의 값은 F_k(u) = y_k, grad F(u) = mu u. 이때 E[F_k(x) | D0] = y_k <u,x>^k.
D1, D2 의 값: Psi = <g_1, x_1> + <g_2, x_2>, (x_1, x_2)^T = Delta C^{-1} (m_p, nu_p)^T 라 하고
  자료 Z 의 값 := E[Z | D0] + Cov_u(Z, Psi).   (1)
Psi 는 D1 의 원소의 선형결합이므로, 이 값들을 주었을 때 임의의 Z 에 대해 E[Z | D] = E[Z | D0] + Cov_u(Z, Psi) 이다.

주의 1. (1) 은 고정점 방정식과 같다. x 가 u 에 수직이고 K0 가 K 의 1/A 항을 뺀 것이면, g_i 의 값은 (Delta^{-1} M)_i + (K0''(X)[Delta] M)_i 이고 이것이 TAP 함수 F(m,nu) 의 정류 방정식의 u 에 수직인 성분이다(PLANT.md 의 Phi). 증명에는 (1) 만 쓴다.

v 의 지수: v = z + sqrt(1-|z|^2) e, z in span(u,m,nu), <z,u> = q.
  R_pl(z) = (1/2) log(1-|z|^2) - (1/2) log(V(z)/A) - (1/2) res^T J^+ res + sum y_k^2/(2c_k),
  J, res = (F_k(v), d_x F(v) (x in span(u,m,nu,e))) 의 D 조건부 공분산과 (목표 - 조건부 평균), 목표는 F_k(v) = y_k, grad F(v) = mu v.
  V(z) = span(u,m,nu,e) 에 수직인 단위벡터 eta 에 대해 d_eta F(v) 의 D 조건부 분산(D 에서 eta 방향은 d_eta F(u), <g_1,eta>, <g_2,eta> 뿐이고 값은 0).

## 2. 정리
(S') 아래에서 (i) R_pl(m) = G(X*, r), (ii) z = m 에서 <z,u> = q 를 지키는 방향의 기울기가 0 이다.

## 3. 준비
b = 1-r, w = sqrt(b), psi = (rho0-rho)/w, V = A - xi'(r).

(A) 두 점 공분산. <x,u> = <m,u> = q, <s,u> = <nu,u> = tau 일 때 Cov_u(Lam_{x,s}, Lam_{x',s'}) 는 겹침 (<x,x'>, <x,s'>, <s,x'>, <s,s'>) 의 함수이고, <x,s'> = <s,x'> 이면
  K - kap_0,  kap_0 = sum c_k (lam_k q^k + k q^{k-1} tau)^2
이다(kap_0 은 F_k(u) 조건의 몫, K 의 1/A 항은 grad F(u) 의 u 에 수직인 성분의 몫). kap_0 은 겹침 X, S 에 의존하지 않으므로 아래의 미분과 차에서 모두 상쇄된다. (6) 의 두 항에서도 같은 상수 c_k q^k (lam_k q^k + k q^{k-1} tau) 가 빠진다. 미분하면 x_i 가 u 에 수직일 때
  Cov_u(<g_i, x>, Lam_{v,s}) = K'(X)_{i1} <x,v> + K'(X)_{i2} <x,s>   (v, s 의 m, nu 와의 겹침이 X 이고 x 가 u 에 수직일 때),
  Cov_u(<g_i, x>, <g_j, y>) = K'(X)_{ij} <x,y> + (x 와 y 가 각각 m, nu 와의 내적으로만 들어가는 항).   (2)

(B) 정류 조건. IDENTITY.md (1), (2) 에서
  K'(X) = Delta^{-1} C Delta^{-1}   (rho, sig, r 의 정류),   (3)
  [K'(S) - K'(X)]_{12} = mu - (Delta^{-1})_{12},  [K'(S) - K'(X)]_{22} = -(Delta^{-1})_{22}   (rho0, sig0 의 정류).   (4)
K_22 성분은 xi'(x) - xi'(q)^2/A 이므로 (4) 의 둘째에서
  (Delta^{-1})_{22} = -V, 즉 V = -b/det Delta > 0,  sig0 - sig = psi^2 - 1/V.   (5)
lam_k 의 정류: y_k q^k + Cov_u(F_k(v), Lam)|_S - Cov_u(F_k(v), Lam)|_X = y_k. 여기서 |_S 는 겹침 (<v,v'>, <v,s'>) = (1, rho0), |_X 는 (r, rho) 에서의 값.   (6)

(C) 수직 분산. eta 방향의 (d F(u), g_1, g_2) 와 d_eta F(v) (v 의 사영이 m) 는, D0 를 조건으로 주면 g 의 공분산이 K'(X), d_eta F(v) 와 g 의 공분산이 K'(X) e_2 이다. (3) 에서 K'(X) 는 가역이므로 회귀 계수는 e_2, 곧 d_eta F(v) 의 D 로의 회귀는 <g_2, eta> 이다.   (7)
남는 분산은 (A - xi'(q)^2/A) - K'(X)_{22} = A - xi'(r) = V. 따라서 V(m) = V 이고
  (1/2) log b - (1/2) log(V/A) = (1/2) log(-A det Delta).   (8)

## 4. 핵심 보조정리 (사영)
v = m + w e, s = nu + psi e 라 하자. <v,v> = 1, <v,s> = rho + w psi = rho0, |s|^2 = sig + psi^2 = sig0 + 1/V 이다.
보조정리. D0 를 조건으로 준 공간에서 Lam_{v,s} 의 D 로의 직교 사영은
  Pi = Lam_{m,nu} + w <g_1, e> + psi <g_2, e>.
증명. Pi 는 D 의 선형결합이다(Lam_{m,nu} = sum lam_k F_k(m) + sum_k d_nu F_k(m), D2). 모든 Z in D1, D2 에서 Cov_u(Z, Lam_{v,s}) = Cov_u(Z, Pi) 를 보이면 된다.
 - Z = <g_i, x>, x 가 span(u,m,nu) 안: Z 와 Lam_{v,s} 의 공분산은 v, s 의 u, m, nu 와의 내적에만 의존하고 그것은 m, nu 의 내적과 같다. <x,e> = 0, <m,e> = <nu,e> = <u,e> = 0 이므로 Cov_u(Z, <g_j,e>) = 0.
 - Z = <g_i, e>: 왼쪽은 K'(X)_{i1} w + K'(X)_{i2} psi. 오른쪽은 (2) 에서 Cov_u(<g_i,e>, <g_j,e>) = K'(X)_{ij} 이고 Cov_u(<g_i,e>, Lam_{m,nu}) = 0 이라 같다.
 - Z = <g_i, x>, x 가 span(u,m,nu,e) 에 수직: 양쪽 0.
 - Z in D2: 첫째 경우와 같은 이유. 끝.

## 5. (i) 의 증명
승수 theta = (lam*, s) 를 잡는다. res^T J^+ res 는 J theta = res 인 theta 가 있으면 theta.res 이다. J theta = res 는
  E[Z|D] + Cov(Z, Lam_{v,s} | D) = 목표(Z),  Z = F_k(v), d_x F(v)   (9)
이고, 4절로 왼쪽은 E[Z|D0] + Cov_u(Z, Psi + Lam_{v,s} - Pi) 이다.

(5.1) Cov_u(F_k(v), Psi) 는 x_i 에 <v, x_i> 로만 의존한다. <v,x_i> = (Delta C^{-1} C)_{i1} = Delta_{i1}.
 w <g_1,e> + psi <g_2,e> 에서는 x_1 = w e, x_2 = psi e 이고 <v,x_1> = b = Delta_11, <v,x_2> = w psi = Delta_21. 같다. 그러므로
   Cov_u(F_k(v), Psi - w<g_1,e> - psi<g_2,e>) = 0
 이고 (9) 의 왼쪽은 y_k q^k + Cov_u(F_k(v), Lam_{v,s}) - Cov_u(F_k(v), Lam_{m,nu}) 이다. 겹침이 각각 (1, rho0), (r, rho) 이므로 (6) 으로 y_k.

(5.2) Z = d_x F(v), x 가 u 에 수직. E[Z|D0] = 0. Cov_u(Z, <g_i,x_i>) 에서 x_i 가 <v,x_i> 로만 들어가는 항은 (5.1) 과 같이 상쇄되고, <x,x_i> 의 항만 남는다:
   Psi 몫: K'(X)_{2.} Delta C^{-1} M = (Delta^{-1} M)_2 ((3) 사용),  빼는 몫: (K'(X)_{21} w + K'(X)_{22} psi) e.
 Cov_u(Z, Lam_{v,s}) = <x, K'(S)_{21} v + K'(S)_{22} s>, Cov_u(Z, Lam_{m,nu}) = <x, K'(X)_{21} m + K'(X)_{22} nu>. 둘째 행은 셋째 겹침(sig)에 의존하지 않으므로 |s|^2 != sig0 인 것은 상관없다.
 M 성분의 합: [K'(S)-K'(X)]_{2.} M + (Delta^{-1}M)_2 = mu m_p ((4)).
 e 성분의 합: [K'(S)-K'(X)]_{21} w + [K'(S)-K'(X)]_{22} psi = mu w - (Delta^{-1}(w,psi)^T)_2 = mu w. (w,psi)^T = Delta e_1/w 이기 때문이다.
 합이 mu (v 의 u 에 수직인 부분) 이다.
 참고. tau 의 정류는 쓰지 않는다. G 에는 게이지 방향 (lam_k -> lam_k + eps k, 승수 벡터 s -> s - eps v) 이 있어 정류점은 고립점이 아니고, tau 의 조건은 (5.3) 의 오일러 관계로 대신된다. 구간 인증에서는 게이지를 고정해야 한다.
(5.3) x = u. sum_j <v,e_j> d_j F(v) = sum k F_k(v) (오일러) 이고 (5.1) 로 기울인 평균은 mu. (5.2) 의 몫 mu(1-q^2) 를 빼면 q 곱하기 u 성분 = mu q^2, q != 0 이므로 u 성분 = mu q. (9) 가 성립한다.

(5.4) 값. J theta = res 이면 -(1/2) res^T J^+ res = (1/2) theta^T J theta - theta.res 이고
   = (1/2) Var(Lam_{v,s} | D) + E[Lam_{v,s} | D] - sum lam_k y_k - mu rho0.
 평균: E[.|D0] = sum y_k (lam_k q^k + k q^{k-1} tau). Cov_u(Lam_{v,s}, Psi) = sum_i K'(X)_{i1}<x_i,v> + K'(X)_{i2}<x_i,s>, <x_i,s> = (Delta C^{-1} C)_{i2} = Delta_{i2} 이므로 tr(K'(X) Delta) = tr(Delta^{-1} C).
 분산: Var_u(Lam_{v,s}) - Var_u(Pi).
   Var_u(Lam_{v,s}) + kap_0 = K(1, rho0, sig0 + 1/V) = K(S) + K'(S)_{22}/V = K(S) + K'(X)_{22}/V + 1 ((4), (5)).
   Var_u(Pi) + kap_0 = K(X) + (w,psi) K'(X) (w,psi)^T = K(X) + (Delta K'(X) Delta)_{11}/b = K(X) + C_11/Delta_11.
 2x2 대칭 가역 행렬의 항등식 Delta^{-1} = e_1 e_1^T/Delta_11 + (Delta^{-1}e_2)(Delta^{-1}e_2)^T/(Delta^{-1})_{22} 에 C 를 곱해 대각합을 취하면
   tr(Delta^{-1}C) = C_11/Delta_11 + K'(X)_{22}/(Delta^{-1})_{22} = C_11/Delta_11 - K'(X)_{22}/V.
 따라서 (1/2) Var(.|D) = (1/2)[K(S) - K(X)] + 1/2 - (1/2) tr(Delta^{-1}C).
 모두 더하고 (8) 과 sum y_k^2/(2c_k) 를 붙이면
   (1/2)log(-A det Delta) + (1/2)tr(Delta^{-1}C) + 1/2 + (1/2)[K(S)-K(X)] + sum y_k(lam_k q^k + k q^{k-1}tau) - sum lam_k y_k - mu rho0 + sum y_k^2/(2c_k) = G. (i) 끝.

## 6. (ii) 의 증명
a in span(u,m,nu), <a,u> = 0, dv = a - (<m,a>/w) e. (9) 가 성립하므로 포락 정리로 -(1/2)res^T J^+ res 의 미분은 theta 를 고정한 미분이다:
   T = E[W|D] + Cov(W, Lam_{v,s}|D) - mu <s,dv>,  W = sum lam_k d_dv F_k(v) + d_dv d_s F(v).
 목표 mu v 도 z 를 따라 움직인다. J 가 특이행렬이므로 포락 정리를 쓰려면 계수가 z = m 근방에서 일정해야 한다.
 보조정리(영공간). |z| < 1 이면 J 의 영공간은 오일러 관계 (lam'_k = -k kap, s' = kap v) 의 1차원이다.
 증명. (lam', s') 이 영공간에 있으면 Lam'_{v,s'} 이 D 의 선형결합이다. F_k(x) 와의 공분산을 x 의 다항식으로 보면 D 의 원소는 <x,e> 에 대해 1차 이하이고, Lam' 은 c_k [lam'_k <x,v>^k + k <x,v>^{k-1} <x,s'>] 이다. w' = <v,e> > 0 이라 하자.
 k >= 3 에서 <x,e>^k 의 계수가 0: s'_e = -lam'_k w'/k. <x,e>^{k-1}<x,a> (a in span(u,m,nu)) 의 계수가 0: 앞 식을 넣으면 s'_a = -lam'_k v_a/k. 따라서 s' = kap v, kap = -lam'_k/k.
 다른 차수 k' >= 2 에서는 남는 것이 (lam'_{k'} + k' kap)<x,v>^{k'} 이고 <x,e> 에 대해 k' >= 2 차이므로 계수가 0 이다. 끝.
 (k <= 2 만 있으면 둘째 비교를 쓸 수 없고 영공간이 더 크다. 그래서 k >= 3 을 가정한다.)
 오일러 관계는 확률변수로서 0 이므로 res 는 언제나 이 영공간과 정합한다. 그러므로 J^+ 는 z = m 근방에서 매끄럽고 theta 를 고정한 미분이 옳다.
 E[W|D0] = 0 (dv 가 u 에 수직). W 는 5.2 의 계산에서 둘째 행을 첫째 행으로 바꾼 것이고, 달라지는 점은 둘이다.
 (가) W 와 <g_2,x_2> 의 공분산에는 <s,x_2> 에 의존하는 항 xi''(r) <m,dv> <s,x_2> 가 있다. Psi 에서 <s,x_2> = Delta_22 = psi^2 - 1/V, 빼는 몫에서는 psi^2. 나머지 내적(<v,x_1>, <v,x_2>, <s,x_1>)은 양쪽이 같다. 차는 -(1/V) xi''(r) <m,a>.
 (나) Cov_u(W, Lam_{v,s}) 의 v 계수는 K' 의 11 성분을 셋째 겹침 |s|^2 에서 잰 것이라 K'(S)_{11} 과 다르지만, <v,dv> = 0 이라 기여가 없다.
 kap = [K'(S)-K'(X)]_{11} + (Delta^{-1})_{11} 라 두면 <x_i,dv> 항과 (4) 에서 T + mu<s,dv> 는
   <dv, kap v + mu s - (Delta^{-1}(w,psi)^T)_1 e> - xi''(r)<m,a>/V,  (Delta^{-1}(w,psi)^T)_1 = 1/w.
 (M 성분: ([K'(S)-K'(X)] + Delta^{-1})_{1.} M = kap m_p + mu nu_p. e 성분: [K'(S)-K'(X)]_{1.}(w,psi)^T = kap w + mu psi - 1/w.)
 <v,dv> = 0, <e,dv> = -<m,a>/w 이므로 T = <m,a>/b - xi''(r)<m,a>/V.
 (1/2) log(1-|z|^2) 의 미분은 -<m,a>/b.
 -(1/2) log V(z): V(z) = Var(d_eta F(v)) - h^T P^{-1} h, h 는 eta 방향 자료와의 공분산. (7) 에서 P^{-1}h = (0,0,1) (<g_2,eta> 자리)이고 그 성분의 변화는 d xi'(<v,m>) = xi''(r)<m,a> 이므로 dV = -2 xi''(r)<m,a>, 몫은 +xi''(r)<m,a>/V.
 합은 0. 끝.

## 7. 검산 (C 1.64, C 1.645, A 1.571, A 1.572. 사슬을 쓰지 않고 G 의 정류점을 뉴턴법으로 풂, 정류 잔차 1.5e-15 이하)
 4절의 사영 1.1e-16, 식 (9) 3.1e-14, (5) 의 V 1.8e-15, 쌍대 값 - G 8.7e-16, 포락 기울기 1.1e-15 (모두 네 경우의 최대).
 독립 코드(plant.py 의 유사역행렬)로 잰 R_pl(m) - G: A 두 경우 4e-13 이하, C 두 경우 6e-10 이하(20차 항의 유사역행렬 절단 오차로 보임).
 대조: v 를 1% 옮기면 사영 식이 5e-3 이상, Psi 를 1% 바꾸면 (9) 가 .14 이상 깨진다.
 (1) 로 정의한 값과 긴 사슬에서 읽은 값의 차: C 5.5e-7 이하, A 1.6e-4 이하(사슬이 덜 수렴한 몫).

## 8. 이 정리가 주지 않는 것
 - z = m 이 R_pl 의 전역 최댓값이라는 것(수치로만 확인, PLANT.md). (ii) 는 정류점이라는 것까지다.
 - G = T (복제 식의 n -> 0): IDENTITY.md 4절의 다시 쓰기. 수치로 1e-15.
 - (S') 의 해의 존재, 참 모형과의 비교, D2 스칼라의 집중.
