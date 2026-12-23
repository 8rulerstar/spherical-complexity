# 항등식: 고정점의 자유에너지 요동 = 복제 지수의 이차 계수 (2026-12-23)

지위: AI 가 쓴 증명. 독립 AI 심사 1회(공식과 증명은 맞음, 필수 1건: 가정 (c) 의 보강. 권장과 함께 아래에 반영, 반영본은 재심사 전). 사람 검토 없음. 유한 차원 함수들 사이의 대수적 항등식이며, 실제 개수의 상한이나 하한은 다루지 않는다. 검산 above/idchk.py, 출력 above/id*.out.
기호는 IDENTITY.md, PLANT_ID.md 를 따른다.

## 1. 설정
S = (1, rho0, sig0), X = (r, rho, sig) 를 대칭 2x2 행렬로도 쓴다. D = S - X (= Delta), h = (q, tau), C = X - h h^T.
K 는 Lam_{m,nu} 의 공분산 함수(1/A 항을 뺀 것), kap0 = sum c_k (lam_k q^k + k q^{k-1} tau)^2. K 를 대칭이 아닌 2x2 행렬로 넓힌 것도 K 라 쓰고 K(Y^T) = K(Y) 이다. K' 은 기울기(dK = tr(K'^T dY)), S_X(Y) = K''(X)[Y].
G(Th) 는 IDENTITY.md 의 함수, Th = (lam, rho0, sig0, rho, sig, tau; q, r).

가정
 (a) Th* 는 q, r 이 아닌 변수에 대한 G 의 정류점이고, 게이지 방향(lam_k -> lam_k + eps k, s -> s - eps v)을 빼면 헤시안이 비퇴화.
 (b) r = q 이고 dG/dr = 0. det D < 0, C > 0.
 (c) 4절의 Om(0; .) 의 z* 에서의 헤시안이 비퇴화이고, 소거를 따로 할 수 있도록 (c1) (l, g_1, g_2) 의 span 성분의 D0 조건부 공분산(5x5)이 가역, (c2) G 블록 Y -> D^-1 Y D^-1 - S_X(Y) 가 대칭행렬 위에서 가역. (c1), (c2) 가 있어야 E(C,l) 이 (C*, l*) 근방에서 매끄럽게 정의된다. (c2) 는 (H2) s < 1 에서 나온다.
(a), (b) 에서 (PLANT_ID.md 3절 (3))  K'(X) = D^-1 C D^-1.   (1)

Q := K(X) - kap0 - (1/2) tr( (D^-1 C)^2 ).

## 2. 정리
 (i) 고정된 q 에서 s(x,q;y) 의 x = 1 에서의 2계 도함수는 Q 이다. ((a) 만 쓴다.)
 (ii) E(C,l) 을 ABOVE.md 2단계의 고정점 개수의 지수, F = l + Phi(C) 라 하면 sigma^2 = F'(-E'')^{-1}F' = Q 이다. 여기서 l* = l0 + tr(K'(X*) D), l0 = E[Lam_{m,nu} | D0]. Phi 는 X* 근방 전체에서 고정점의 방정식의 결정적 계수가 A(X) = 2 Phi_X 이고, X* 에서 A = -D^-1 - S_X(D) 인 매끄러운 함수이면 무엇이든 된다.
따라서 sigma^2 = s''(1) 이다. ABOVE.md 의 전개(G_E, G_y, H 의 정의는 거기)에 넣으면, y*(E) 가 Sigma(y) 의 비퇴화 최대점이고 q* 가 G 의 정류점이며 G(E_c) = 0, Q + G_y^T H^-1 G_y > 0 일 때
  c = G_E^2 / ( 2 ( Q + G_y^T H^-1 G_y ) ),  Q = K(X) - kap0 - (1/2) tr((D^-1 C)^2).

## 3. (i) 의 증명
Gam_n(Th) := n [ G(Th) - (1/2) tr(D^-1 C) ] + (1/2) log det(1 + n D^-1 C) + (n^2/2)(K(X) - kap0),  r = q.
(3.1) s(1+n, q; y) = (1+n) Sigma(y) + ext Gam_n.
 정수 n >= 2 에서. u 를 심은 뒤 v_1..v_n (서로 겹침 q, u 와 겹침 q)의 조건 F_k(v_a) = y_k, grad F(v_a) = mu v_a 에 승수 lam_k, s_a 를 붙인다. s_a 와 v_b, s_b 의 겹침을 S, X 로 놓으면
  부피 (1/2) log det( D (x) I + C (x) J ) = (1/2)[ n log det D + log det(1 + n D^-1 C) ],
  지수 (1/2) Var_u(sum Lam_{v_a,s_a}) + 평균 - 목표 = (n/2)(K(S) - K(X)) + (n^2/2)(K(X) - kap0) + n[...].
 (Var_u = n(K(S) - kap0) + n(n-1)(K(X) - kap0).) 나머지는 G 의 상수항이다.
 실수 n 에서. n log det D + log det(1 + nD^-1C) = (n-1) log det D + log det(D + nC) 이고, sig0 와 sig 는 두 로그의 22 성분과 일차항에만 들어가므로 직접 소거된다. 일차항의 계수는 D_22 에 대해 (n-1)V/2, (D + nC)_22 에 대해 V_n/2, V = A - xi'(q), V_n = A + (n-1) xi'(q) - n xi'(q)^2/A 이고, 소거의 결과가 s 의 -(1/2) logdet(xi'(Q)/A) 이다. 남는 (lam, rho0, rho, tau) 의 식은 계수가 n 의 유리함수인 이차식이라 그 정류값도 유리함수이고, 정수 n >= 2 에서 -(1/2) v^T C_x^-1 v (x = 1 + n, 이것도 유리함수) + (u 의 몫)과 같으므로 극과 추가 퇴화를 뺀 모든 n 에서 같다. n = 0 근방은 (a) 때문에 여기에 든다.
(3.2) 전개. (1/2) log det(1 + nB) = (n/2) tr B - (n^2/4) tr B^2 + O(n^3) 이므로
  Gam_n = n G(Th) + (n^2/2) Q(Th) + O(n^3).
 Gam_n 도 게이지 불변이다(목표의 변화 eps(sum k y_k - mu) = 0). 게이지를 고정하면 (a) 와 음함수 정리로 Gam_n/n 의 정류점 Th_n = Th* + O(n) 이 있고, G 의 기울기가 Th* 에서 0 이므로
  ext Gam_n = n G(Th*) + (n^2/2) Q(Th*) + O(n^3).
 (3.1) 에서 s''(1) = Q. 끝.

## 4. (ii) 의 증명
### 4.1 르장드르 변환
Psi(a) := ext_{C,l} [ E(C,l) + a F(C,l) ]. E 가 (C*, l*) 에서 값 0, 기울기 0 이므로 Psi''(0) = F'(-E'')^{-1}F' = sigma^2.
l 을 소거한다. (l, g_1, g_2) 는 D0 를 조건으로 결합 가우스이고 Cov_u(<g_i,x>, l) = sum_j K'_ij <x,M_j>, Var_u(l) = K(X) - kap0, M = (m_p, nu_p). 고정점의 조건은 g_i = -(A M)_i. a l 의 기울임은 평균을 a K' M 만큼 옮기므로
  Psi(a) = ext_C { a(l0 + Phi) + (a^2/2)(K(X) - kap0) + (1/2) log det C - (1/2) log det K' + 1 - (1/2) b^T V_g^-1 b + L(X) },  b_i = -((A + aK')M)_i.
 이차형식은 x_i in span(M) 에 대한 정류값 -(1/2) b^T V_g^-1 b = ext_x [ (1/2) Var_u(<g_1,x_1> + <g_2,x_2>) - <b,x> ] 이고, P_ij = <x_i, M_j> 로 쓰면
  Var_u = tr(K' P C^-1 P^T) + tr(P S_X(P^T)^T),  -<b,x> = tr((A + aK') P).
 L 은 행렬식의 지수이고 다이슨 방정식의 해에서 정류값
  L = ext_G [ -log|det G| - tr(A G) - (1/2) tr(G S_X(G)) ] - 2   (G 는 대칭)
 이다(정류점에서 tr(AG) + tr(G S_X(G)) = -2 라 EXIST.md (3b) 의 식과 같다).
 정리하면 Psi(a) = a l0 + ext_z Om(a; z), z = (C, P, G),
  Om = a Phi + (a^2/2)(K(X) - kap0) + (1/2) log det C - (1/2) log det K' - 1 + (1/2) tr(K' P C^-1 P^T) + (1/2) tr(P S_X(P^T)^T)
       + tr((A + aK')P) - log|det G| - tr(AG) - (1/2) tr(G S_X(G)).
### 4.2 a = 0
z* = (C*, D, D) 가 정류점이고 값은 0 이다. (1) 에서 K' D C^-1 = D^-1, C^-1 D K' D C^-1 = C^-1, D C^-1 D = K'^-1 이고,
 dP: K' P C^-1 + S_X(P^T) + A = D^-1 + S_X(D) + A = 0.  dG: -G^-1 - A - S_X(G) = 0.
 dC: (1/2)[C^-1 - C^-1 P^T K' P C^-1] + (1/2) S_X( P C^-1 P^T - K'^-1 ) + (P = G 이면 상쇄되는 항) = 0.
### 4.3 1차 응답
(c) 로 정류점 z_a = z* + a (dC, p, g) + O(a^2) 가 하나로 정해진다. k := S_X(dC), dA := A 의 dC 방향 미분, T := S_X 의 X 미분(T[Y,Z] = K'''[Y,Z]) 라 하고
  J := D k D - dC + C D^-1 p + p^T D^-1 C
로 둔다. 방정식의 1차 부분은
 (dG)  D^-1 g D^-1 - S_X(g) = dA + T[dC, D].
 (dP)  k D C^-1 + K' p C^-1 - D^-1 dC C^-1 + S_X(p^T) + T[dC,D] + dA + K' = 0.
 (dC)  (1/2)A + S_X(D) - (1/2) C^-1 J C^-1 + (1/2) S_X( D C^-1 J C^-1 D ) + (p - g 에 대해 선형인 항) = 0.
 (dC) 의 첫 두 항은 a Phi 와 a tr(K'P) 의 X 미분이다(dPhi = (1/2) tr(A dX)). 나머지는
   d[C^-1 - C^-1 P^T K' P C^-1] = - C^-1 J C^-1,  d[P C^-1 P^T - K'^-1] = D C^-1 J C^-1 D
 에서 나온다(d K'^-1 = -K'^-1 k K'^-1 과 (1) 을 대입).
주장. p = g (대칭) 이고
  J = - C D^-1 C.   (R)
 검증. p = g 대칭이라 하자. (dP) 에 (dG) 를 넣으면 D^-1 [ D k D + C D^-1 p - dC + p D^-1 C + C D^-1 C ] C^-1 = 0, 곧 (R) 이다. (dC) 에 (R) 을 넣으면 C^-1 J C^-1 = -D^-1, D C^-1 J C^-1 D = -D 이므로
   (1/2)A + S_X(D) + (1/2) D^-1 - (1/2) S_X(D) = (1/2)( A + S_X(D) + D^-1 ) = 0. 성립한다.
 남은 방정식은 (dG) 와 (R) 이고 미지수 (dC, p) 에 대해 대칭행렬 두 개의 식 두 개(6 대 6)이다. 동차 문제의 해 (dC, p) 가 있으면 (dC, p, p) 가 Om(0; .) 의 헤시안의 영벡터이므로(위의 계산에서 상수항을 빼면 된다) (c) 로 0 이다. 따라서 해가 하나 있고, 유일성으로 이것이 응답이다.
### 4.4 값
포락 정리로 Psi'(a) = l0 + d_a Om(a; z_a), 따라서
  Psi''(0) = K(X) - kap0 + d(Phi)[dC] + d( tr(K'P) )[dC, p] = K(X) - kap0 + (1/2) tr(A dC) + tr(S_X(D) dC) + tr(K' p)
           = K(X) - kap0 + (1/2) tr( S_X(D) dC ) - (1/2) tr( D^-1 dC ) + tr(K' p).
 tr(S_X(D) dC) = tr(D S_X(dC)) = tr(D k) (S_X 의 대칭성). (R) 에 D^-1 을 곱해 대각합을 취하면 (1) 로
  tr(D k) - tr(D^-1 dC) + 2 tr(K' p) = - tr( D^-1 C D^-1 C ).
 따라서 Psi''(0) = K(X) - kap0 - (1/2) tr((D^-1 C)^2) = Q. 끝.

## 5. 풀이 (증명에 쓰지 않음)
같은 답이 가우스 보간으로도 나온다. 상관이 t 인 두 장에서 찾은 고정점의 겹침 C_t 가 C_t = t D K'(X_t) D 를 따른다고 하면(상태 진화), 분산 공식 Var = int_0^1 [K(X_t) - kap0] dt 를 부분적분해
  K(X) - kap0 - int_0^1 tr( D^-1 C_t D^-1 dC_t ) = Q.
 즉 (1/2) tr((D^-1 C)^2) 은 장이 달라질 때 고정점이 함께 움직여 요동을 줄이는 몫이다.

## 6. 검산 (above/idchk.py, 배정밀도)
| 모형 | Q | s''(1) 과의 상대차 | sigma^2 와의 상대차 |
|---|---|---|---|
| A | .001535736304 | 9e-13 | 2e-11 |
| B | .002714341413 | 5e-13 | 4e-12 |
| C | .014134874696 | 5e-13 | 3e-12 |
| D | .011059290988 | 8e-13 | 5e-12 |
- (3.1): n = -.02, -.1, .05 와 q = q*, q* - .02 에서 차 3e-16 이하. n 이 정수가 아니고 q 가 정류점이 아니어도 맞다.
- 4절: Om(0; z*) = 0 (2e-13 이하), Om 의 정류값의 2계 도함수와 Q 의 상대차 9e-11 (A), 1e-11 (B), 2e-9 (C), 5e-8 (D). 응답을 헤시안으로 풀면 p = g, p 대칭, (R) 이 상대 오차 2e-7 이하(헤시안의 조건수 3e8 ~ 4e9).

## 7. 모형마다 확인할 것
c 를 엄밀한 수로 내려면 (a), (c) 의 비퇴화와 E'' < 0 을 구간으로 확인해야 한다. 이 문서는 수치로만 보았다.
