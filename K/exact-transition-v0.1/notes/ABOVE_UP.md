# E_c 바로 위의 상한: S_+ <= Sigma - c d^2 + o(d^2) (2026-12-23)

지위: AI 가 쓴 증명 초안. 독립 AI 심사 1회(필수 1건: 0절의 카츠-라이스를 횔더 부등식으로. 권장과 함께 반영, 재심사(2026-12-23)에서 필수 없음. 심사자의 손 유도로 보조정리 0, 1 과 3절을 확인). 사람 검토 없음. EXIST.md, SE.md, PLANT_ID.md, UPPER_EC.md, VAR_ID.md 의 초안을 전제로 한다. 기호는 그 문서들을 따른다.

## 정리 C+
E = E_c + d. 차수별 에너지 y (sum y_k = E) 마다 q*(y), 고정점 X*(y), G(y) 를 둔다. E_c 와 y* = y*(E_c) 에서 다음을 가정한다.
 (U1) (H1), (H2), (H3), (H6), 그리고 VAR_ID.md 의 (a)~(c). G(y*) = 0, q* 는 G 의 비퇴화 정류점.
 (U2) UPPER_EC.md 정리 U 의 (P): Q(t) < 0 (t in [-1,1), t != 0), t -> 1 의 극한 < 0, Q''(0) < 0. 그리고 E_c < E_b, Sigma(E_c) > 0.
 (U3) 고정점 자료 a = (C, l, 나머지 D2 스칼라의 기저) 에 대한 고정점 개수의 지수 Ev(a) 의 a* 에서의 헤시안이 음의 정부호.
 (U4) G_E > 0 (E 를 늘릴 때 y*(E) 를 따라).
그러면 S_+(E_c + d) <= Sigma(E_c + d) - c d^2 + o(d^2) (d -> 0+),  c = G_E^2 / (2 (Q + G_y^T H^-1 G_y)), Q 는 VAR_ID.md 의 닫힌 식.

## 0. 환원
y 를 고정하고 V_K = int exp( -(NK/2)( |grad_sph F(v)|^2 + sum_k (F_k(v)-y_k)^2 ) ) dv, a_K = lim N^-1 log E V_K. Z_y 를 값이 y 의 작은 창에 드는 임계점의 수라 하면, 임의의 eta > 0 에서
  P(Z_y >= e^{Nx}) <= P(V_K >= e^{N(a_K+eta)}) + e^{-Nx} E[ Z_y 1{V_K < e^{N(a_K+eta)}} ],
첫 항은 e^{-N eta} 이하이다. 둘째는 카츠-라이스와 횔더 부등식으로, 임의의 p > 1 에 대해 e^{N(Sigma(y)+o(1))} P_u( V_K < e^{N(a_K+eta)} )^{1-1/p} 이하이다. 여기에 필요한 E|det|^p <= e^{o(N)} (E|det|)^p 는 원고의 행렬식 보조정리(bracket.tex 157~168줄)의 증명에서 지수 2 를 p 로 바꾼 것이다: 가우스 집중의 오차가 C p^2/theta^2 로 N 에 무관하다. (코시-슈바르츠 p = 2 로는 확률의 제곱근만 나와 c 가 절반이 된다.) p 는 마지막에 무한대로 보낸다. V_K 는 u 와 무관한 장의 함수라는 점을 쓴다. H = -Sigma''(y) 는 sum y_k = E 위에서 양의 정부호이다(B - A = sum k(k-2) c_k > 0). 따라서 다음을 보이면 된다:
  (0.1) G(y) > 0 이면 inf_{K, eta} limsup N^-1 log P_u( V_K < e^{N(a_K+eta)} ) <= - G(y)^2/(2Q) + o(d^2),  |y - y*(E)| <= C0 d 에서 균등.
0.1 에서 정리: Sigma(y) = Sigma(E) - (1/2) eta^T H eta + O(|eta|^3), eta = y - y*(E), G(y) = G_E d + G_y.eta + O(d^2). |eta| >= C0 d 는 앞 항만으로, 나머지는
  max_eta [ -(1/2) eta^T H eta - (G_E d + G_y.eta)_+^2/(2Q) ] = - c d^2
로 끝난다. y 의 창은 유한 개로 덮는다.

## 1. 보조정리 0: 이웃 수의 1차 변화는 TAP 값의 1차 변화
자료가 (C, l) 이고 g_i 의 값이 고정점 방정식 -(A(C)M)_i 를 만족할 때, z = m 에서의 조건부 1차 모멘트의 초과 지수를 v(C,l) 이라 하면 (C*, l*) 에서 dv = dl + dPhi. 나머지 D2 스칼라에 대한 1차 변화는 0.
증명. 이차형식을 승수 theta 에 대한 정류값으로 쓰면 theta 를 어떻게 매끄럽게 움직여도 1차까지 맞다. theta = (lam*, s = nu + psi e), v = m + w e, w^2 = 1-r, psi(C) = (rho0* - rho)/w 로 잡는다. <v,s> = rho0* 가 고정된다. PLANT_ID.md 4절의 사영 Pi = Lam_{m,nu} + w<g_1,e> + psi<g_2,e> 는 정류 조건을 쓰지 않으므로 모든 C 에서 옳고, e 방향의 g 의 값은 0 이라 E[Lam_{v,s} | D] = l 이다. 그러므로 D2 는 l 로만 들어가고
  v = l + (1/2) log(1-r) - (1/2) log(V/A) + (1/2)[ K(1,rho0*,sig+psi^2) - K(X) - (w,psi)K'(X)(w,psi)^T ] - mu rho0* + 상수 + O(2차),  V = A - xi'(r).
Phi = (1/2) log|det D| + (1/2)[K(S*) - K(X) - tr K'(X)D] - mu rho0*, D = S* - X, D_11 = w^2, D_12 = w psi 이다. h := psi^2 - D_22 라 하면 det D = -w^2 h 이고, K 는 셋째 겹침에 대해 1차이고 그 계수의 차가 A - xi'(r) = V 이므로
  v - l - Phi = 상수 + (1/2)( V h - log(V h) ) + O(2차).
PLANT_ID.md (5) 에서 C* 에서 V h = 1 이고 x - log x 는 x = 1 에서 정류이다. 끝.
(수치: above/resp.py 의 dR = dF (B, C, D. A 는 재지 않음), 그리고 G - TAP - 상수 = 1/2.)

## 2. 보조정리 1: 자료를 준 뒤의 아래 꼬리
a 가 a* 에서 rho = O(d) 이내, x 를 심고 자료 a 를 준 법칙 P_{x,a}. 임의의 R0 와 kap > 0 에 대해 K = d^{-3/2} 로 잡으면 작은 d 에서
  P_{x,a}( V_K < exp N( a_K + v(a) - C(1+R0) sqrt(kap) d - C d^{3/2} ) ) <= exp(-R0 d^2 N)   (N 이 클 때).
C 는 R0, kap, d 에 무관하다.
UPPER_EC.md 4단계의 립시츠 상수 CK 로는 d^2 크기의 비율이 나오지 않는다. 전형적인 두 이웃이 거의 직교한다는 것을 쓴다.
증명.
(2.1) 창. V' 을 span(u,m,nu) 로의 사영이 m 에서 zeta 이내인 v 의 부피라 한다. V' <= V_K. v = (사영) + w e, t = e.e'. E V' >= exp N(a_K + v(a) - C/K - o(1)) (o(1) 은 zeta -> 0). 1/K = d^{3/2}.
(2.2) 두 점. E V'^2 = (E V')^2 int exp N(Q_{K,a}(t)+o(1)) dt. e 와 e' 이 직교하면 두 점의 조건부 관측은 공분산이 0 이거나(수직 방향, 스칼라) 값과 목표가 모두 0 인 성분(d_{e'}F(v), d_e F(v')) 뿐이므로 Q_{K,a}(0) = 0. UPPER_EC.md (3.1) 과 같이 1차 계수는 최적 승수의 theta* 로부터의 어긋남의 제곱, 곧 O((1/K + rho)^2) = O(d^2) 이고 2차 계수는 -c1 < 0 이다. t 가 0 에서 떨어진 곳은 (U2) 의 여유와 (3.2), (3.3) 이 a, y, K 에 대해 균등하게 음수로 남는다. 따라서 ep := kap/K = kap d^{3/2} 에 대해 작은 d 에서
   sup_t Q_{K,a} <= C d^4,   sup_{|t| >= ep} Q_{K,a} <= -(c1/2) kap^2 d^3.
(2.3) 좋은 집합. <.> 을 V' 의 깁스 평균(짝수 겹은 독립 복사본)이라 하고
   A0 = { V' >= E V'/2,  <1{|t| >= ep}> <= ep^2,  <K |x(v)|^2> <= C2 },  x(v) = (grad_sph F(v), (F_k(v)-y_k)_k).
 페일리-지그문트로 첫 조건의 확률은 e^{-C d^4 N} 이상. E[ V'^2 <1{|t|>=ep}> ] <= (E V')^2 e^{-c kap^2 d^3 N}, d^3 >> d^4 이므로 첫 조건 아래 둘째가 깨질 확률은 그보다 지수적으로 작다. 셋째: int 1{K|x|^2 > C3} e^{-NK|x|^2/2} <= e^{-N C3/4} V'_{K/2} 이고 E V'_{K/2} <= e^{C N} E V'_K (C 는 K 에 무관) 이므로 C3 를 크게 잡으면 마르코프로 같다. 따라서 P(A0) >= e^{-2C d^4 N}.
(2.4) 이동. 자료를 준 장을 평균 + 표준 가우스 g 의 선형 상으로 쓰면 x(v) = xbar(v) + N^{-1/2} phi(v)^T g. g0 in A0, g' = g0 + r sqrt(N) h, |h| = 1 이면 옌센으로
   log V'(g') >= log V'(g0) - (NK/2) < |x0 + r phi^T h|^2 - |x0|^2 >_0
             >= log V'(g0) - N r K <|x0|^2>^{1/2} <|phi^T h|^2>^{1/2} - (NK/2) r^2 <|phi^T h|^2>.
(2.5) <|phi(v)^T h|^2> <= C(ep + zeta). h 를 재생핵 공간의 원소 h = sum sqrt(c_k) <h_k, x^{k 텐서}>, sum |h_k|^2 = 1, 자료 D 에 직교하는 것으로 본다. 기울기는 d_eta h(v) = <h_eta, Ps(v)>, Ps(v) = (sqrt(k c_k) v^{(k-1) 텐서})_k, sum_eta |h_eta|^2 = sum k |h_k|^2 <= k_max. g_2 의 모든 방향이 D 에 있으므로 <h_eta, Ps(m)> = 0 이고, Pt(v) = Ps(v) - Ps(m) 에 대해 <Pt(v), Pt(v')> = xi'(r + w^2 t) - xi'(r) + O(zeta) = O(|t| + zeta). 따라서
   sum_eta <d_eta h(v)^2> <= k_max || <Pt Pt^T> ||_HS = k_max < <Pt(v),Pt(v')>^2 >^{1/2} <= C(ep + zeta).
 스칼라 F_k(v) 도 F_k(m) in D 로 같다.
(2.6) zeta 를 d, K 다음에, ep 보다 작고 (2.2) 의 창에 의한 오차가 d^4 보다 작게 잡으면 (2.4) 의 손실은 N C( r sqrt(K ep) + r^2 K ep ) = N C( r sqrt(kap) + r^2 kap ) 이하. 가우스 등주 부등식으로 P( dist(g, A0) > sqrt(N)( sqrt(4C d^4) + sqrt(2 R0) d ) ) <= e^{-R0 d^2 N}. r = O(d^2) + sqrt(2R0) d 를 넣으면 끝.

## 3. (0.1) 의 증명
1. EXIST.md (iii) 으로 고정된 작은 rho1 에 대해 자료가 a* 에서 rho1 이내인 좋은 고정점이 없을 P_u 확률은 e^{-c(rho1) N} 이하이고, c(rho1) 은 d 와 무관하다. y 에 대한 균등성은 EXIST.md 가 아니라 SE.md 58줄(그람 행렬이 수렴하는 부분열)과 COUNT.md 42줄(값의 창)에서 온다. d 가 작으면 G^2/(2Q) = O(d^2) 보다 크므로 무시된다.
2. 좋은 고정점이 있으면 EXIST.md 5절의 계산(카츠-라이스, 코시-슈바르츠, 행렬식의 이차 모멘트)을 자료의 값까지 적분해서
   P_u(V_K 작음, 자료가 rho1 이내) <= int da e^{N(Ev(a)+o(1))} P_{x,a}(V_K 작음)^{1/2}.
   행렬식의 지수는 C 에 연속이다: s < 1 이라 다이슨 해가 C* 근방에서 해석적이고 0 이 벌크 밖이다(EXIST.md 1절 보조정리).
3. |a - a*| >= C4 d: (U3) 으로 Ev(a) <= -c C4^2 d^2. C4 를 크게 잡아 목표보다 작게 한다.
4. |a - a*| <= C4 d: 보조정리 1 을 R0 = 2(목표의 비율/d^2 + 1) 로 쓴다. tau := C (1+R0) sqrt(kap) d + C d^{3/2} + eta. 순서: C4, 그에 따른 C, R0, 그다음 kap, 마지막에 d. v(a) >= tau 이면 확률^{1/2} <= e^{-R0 d^2 N/2} 라 목표보다 작다. v(a) < tau 이면 Ev(a) 만 쓴다. 보조정리 0 으로 v(a) = G + (dF) + O(d^2), 그리고 Ev 의 이차형식에서 dF = F'(a - a*) 의 제약 최소 비용은 (dF)^2/(2 sigma^2), sigma^2 = Q (VAR_ID.md (ii). 나머지 스칼라 위로 최대화하면 거기의 E(C,l) 이다). 그러므로
   sup{ Ev(a) : v(a) < tau } <= -(G - tau - O(d^2))_+^2/(2Q) + O(d^3).
5. eta -> 0, d -> 0, 마지막에 kap -> 0 으로 보내면 (0.1). 끝.

## 4. 가정의 확인 상태
| 가정 | A | B | D | C |
|---|---|---|---|---|
| (U1) 의 (H1)~(H3), (H6), (U2) | certup.py 인증(E_c 를 덮는 조각) | 같음 | 같음 | 인증(general/m/k20_56_14/out/pair.log). 아래쪽 절반도 인증(out/run1.log 114/114 조각, out/loc.log, 2026-12-23) |
| (U1) 의 VAR_ID (a)~(c), (U3) 의 (C,l) 부분, (U4) | 부동소수(upper2.py, idchk.py). (U4) 는 인증된 dG*/dE > 0 과 같은 양 | 부동소수 | 부동소수 | 부동소수 |
| (U3) 의 나머지 스칼라 | 조건부 가우스 공분산이 비퇴화이면 자동. 따로 확인하지 않음 | 같음 | 같음 | 같음 |

## 5. 약한 곳 (심사에서 볼 것)
- (2.2) 의 균등성: a 와 1/K 를 함께 움직일 때 t -> 1 근처의 여유.
- 3절 2 의 행렬식 이차 모멘트를 C != C* 로 넓힌 것은 EXIST.md 5절의 문장을 그대로 옮긴 것이다.
- E V'_{K/2} <= e^{CN} E V'_K 의 C 가 K 에 무관한 것: 기울기의 정칙화된 밀도에서 K 의존은 -(1/2) log K 의 차 (1/2) log 2 와 O(1/K) 뿐이라는 계산에 기댄다.
