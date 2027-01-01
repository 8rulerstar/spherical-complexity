# 보조정리 D (C3) 와 보조정리 C (C1) 의 증명 (2026-12-31)

상태: AI 가 유도했고 사람 검토 없음. 기호는 33-family/proof.md (이하 [P]) 와 32-energy-exponent 원고 (이하 [E]) 를 따른다.
[틈] 은 증명이 없거나 개요뿐인 곳이다. 식마다 대조 스크립트를 적었다 (이 폴더의 s1 ~ s8c, 출력은 *_out.txt).
전제로 쓰는 것: [P] 보조정리 A (자료의 매끄러운 연장), [E] 명제 3.2 (prop:source), 명제 3.3 (prop:touch), 보조정리 4.1 (lem:hstar),
Subag (arXiv:1504.02251) 보조정리 6 (소스 480-493행, 증명 1436행 이하. a <= 10 부분은 컴퓨터 계산).

## 0. 먼저 볼 것 (발견한 결함과 주의)

**(F1) (C1), a 짝수이고 b 홀수일 때 [P] 5절의 논법이 틀리다.** [P] 는 "L1 은 순수 a-스핀의 쌍 지수와 지수적으로 작은 만큼만 다르다" 고 했는데,
q -> -p 의 좁은 띠 1 - (q/p)^2 = tt p^(b-a), tt = O(1) 에서는 그렇지 않다. 순수 모형의 값은 Q(1) < 0 (a=4 에서 -.0128) 인데
정확한 L1 은 띠 안에서 0 바로 아래까지 올라간다. 수치 (s8c_out.txt, a=4, rho=.6, x=.45): b = 641, 2561, 10241, 40961 에서
최대 L1 = -4.26e-6, -2.66e-7, -1.67e-8, -1.04e-9 (b^2 을 곱하면 -1.751, -1.747, -1.750, -1.751).
원인: f_a 가 짝함수, g 가 홀함수라 임계점 z 마다 -z 근처 (거리^2 이 p^(b-1) 정도) 에 짝 임계점이 있다. 5.5절의 어림 계산으로는

    sup_띠 L1 = -(1 - v t^2) (p b_0/(b t))^2 / 4 (1 + o(1)),   띠의 중심 tt_* = 4 rho t^2 p^(a-2)/(1 - v t^2),

이고 수치와 서너 자리 맞는다 (a = 4, 6, 8, 10). 따라서 (C1) 자체 (L1 <= 0) 는 수치로는 성립하지만 여유가 b^(-2) 정도이고,
"sup_q L1/q^2 < 0 이 b 에 대해 고르다" 는 거짓이다. 이 띠에서의 증명은 없다 [틈]. a, b 가 둘 다 짝수이거나 a 가 홀수 (b 짝수) 이면 띠가 없고 5절의 증명이 통한다.
b 가 짝수인 경우만 지금까지 수치로 봤기 때문에 ([P] 8절의 b 는 전부 짝수) 드러나지 않았다.

**(F2) U1, U2 는 k 의 한 값에서만 잰다.** [E] criterion.tex 의 정의는 U1 = sup T(E, y', k_1, h', l', rho) (k = k_1 고정), U2 도 k = k_2 고정, U0 만 k 가 [k_1, k_2] 를 돈다.
"U1 은 k <= k_1 전체" 가 아니다. 그리고 그렇게 넓히면 거짓이 된다: 고정된 kappa = (k - p)/eps 에서 U1 꼴 제약 아래 sup (T_red - T) 는
kappa 가 충분히 음이면 양수다. 격자에서 a=3 은 kappa = -.4 부터, a=4 는 kappa = -1 부터 양수 (s6_out.txt: a=3, b=40960 에서 kappa = -.4 일 때 +2.5e-3, -1 일 때 +.098, -20 일 때 +1.73.
정확한 모형 lim.py 로도 a=3, b=2560, kappa = -.6 에서 U0 = U12 = +1.62e-2, s6_lim_out.txt). 따라서 k_1 = p - kappa_a eps 의 kappa_a 는 작아야 하고,
[P] 의 선택 (psi < 0 인 구간 안) 이면 된다. psi 의 음의 근은 a=3 에서 -.319, a=4 에서 -.563.
참고로 psi 는 sup 의 상계일 뿐 kappa 가 0 에서 멀면 같지 않다 (a=4, kappa = -.6: sup = -.0053, psi = +.0053. kappa = +.2: sup = -.047, psi = -.032).

**(F3) D3 (강제성) 은 따로 필요 없다.** 축척 변수가 조밀 집합을 벗어나는 영역을 나눠 다루는 대신, 유한한 eps 에서 제약 집합 전체에 성립하는
쌍대 상계 (보조정리 G, 3절) 를 증명했다: T_red - T <= Psi_eps(kappa) - c (dY^2 + |eta| + |kappa| |r|), Psi_eps = psi + O(eps).
h' 가 O(1) 만큼 내려간 곳, |y'| < 2 sqrt(B), 큰 rho' 가 모두 들어 있다. 다만 이 상계는 O(eps) 만큼 헐겁다 (계수 1.4 ~ 3.4):
b = 2560 에서는 Psi_eps(-.2) 가 양수이고 (a=4: +4.2e-3, a=3: +1.3e-2) 실제 sup 은 음수다. 정리 F 에는 영향이 없지만 이 길로 얻는 b_0 는 크다.

**(F4) [P] 의 틈 중 닫은 것.** 보조정리 A 의 "u 의 음함수 정리" (2.1), "w < 1" (2.1), "(E-h)/eps 의 전개" (2.2).

## 1. 축소 모형의 닫힌 꼴

|tau| = 1, |z|^2 = p, z.tau = k, c = k/sqrt(p) = cos th, s = sin^2 th = (p - k^2)/p. 원 위의 과정 phi 의 공분산은 C(th) = al cos^a th.
z 는 각 0, tau 는 각 th 에 있다. A_0 = h' p^(-a/2), A_1 = rho' p^(-(a-1)/2).

(phi(0), phi'(0)) 의 공분산은 diag(al, al a). (phi(th), phi'(th)) 와 (phi(0), phi'(0)) 의 공분산은 [[C, -C'], [C', -C'']] (th 에서), C' = -al a c^(a-1) sqrt(s),
C'' = al a [(a-1) c^(a-2) s - c^a]. 조건부 평균과 공분산:

    m_1 = c^a A_0 + c^(a-1) sqrt(s) A_1 = h' (k/p)^a + rho' (k/p)^(a-1) sqrt(s),
    m_2 = -a c^(a-1) sqrt(s) A_0 - [(a-1) c^(a-2) s - c^a] A_1,                                                           (1.1)

    Sig_11 = al [1 - (1-s)^a - a s (1-s)^(a-1)] = s^2 sig_11(s),      sig_11(s) = al sum_{j>=2} C(a,j) s^(j-2) (1-s)^(a-j),  sig_11(0) = v_a/2,
    Sig_12 = al a (a-1) c^(2a-3) s^(3/2)       = s^(3/2) sig_12(s),  sig_12(s) = v_a (1-s)^(a-3/2),
    Sig_22 = al a [1 - a s (1-s)^(a-1) - (1-s)^(a-2) (1 - a s)^2] = s sig_22(s),  sig_22 는 다항식, sig_22(0) = 2 v_a.           (1.2)

유도: Sig = diag(al, al a) - [[C, -C'],[C', -C'']] diag(1/al, 1/(al a)) [[C, C'],[-C', -C'']].
Sig_11 = al - C^2/al - C'^2/(al a), Sig_12 = -C' (C/al + C''/(al a)) = al a c^(a-1) sqrt(s) (a-1) c^(a-2) s, Sig_22 = al a - C'^2/al - C''^2/(al a) 이고
(a-1) c^(a-2) s - c^a = -c^(a-2) (1 - a s). sig_11 > 0 은 이항 분포의 꼬리 확률이라서. sig_22(0) 은 s 의 일차항 -a + (a-2) + 2a = 2a - 2.

v = (v_1, v_2) = (F - m_1, -m_2), M = Sig + diag(0, rho) 이라 하고 v_1 = s a_1, v_2 = sqrt(s) a_2 로 쓰면 2x2 역행렬에서

    v' M^(-1) v = [ (rho + s sig_22) a_1^2 - 2 s sig_12 a_1 a_2 + s sig_11 a_2^2 ] / [ sig_11 (rho + s sig_22) - s sig_12^2 ].     (1.3)

분모는 s = 0 에서 rho v_a/2 > 0. 또 슈어 보수로

    v' M^(-1) v = v_1^2/Sig_11 + (v_2 - Sig_12 v_1/Sig_11)^2/(rho + Sig_22 - Sig_12^2/Sig_11) >= v_1^2/Sig_11 = a_1^2/sig_11(s).            (1.4)

([P] 의 "(1,1) 성분은 (2/(v_a eps^2 nu^2))(1 + O(eps))" 는 (1.3) 에서 s -> 0 일 때 a_1^2/sig_11(0) = 2 v_1^2/(v_a s^2) 이고 s = eps nu/p + O(eps^2) 인 것이다.)

대조: s1_closed.py. 닫힌 꼴 (1.1)-(1.3) 으로 만든 T_red 와 red.py (수치 미분으로 만든 Sig) 의 차는 1e-66 이하. 정확한 쌍 지수와의 차는 b = 2560 에서 2e-8 ~ 8e-7.

## 2. 보조정리 D1

### 2.1 준비: [P] 보조정리 A 의 틈 두 개

(a) F(u) = -log u - (1-u) - theta (1-u)^2/u 는 (0, theta/(1-theta)) 에서 증가, (theta/(1-theta), 1) 에서 감소, F(1) = 0 ([E] 보조정리 3.1).
따라서 (theta/(1-theta), 1) 에서 F > 0 이고 유일근 u 는 (0, theta/(1-theta)) 안, 거기서 F'(u) = (1-u)(theta (1+u) - u)/u^2 > 0. 음함수 정리가 된다.
(b) eps = 0 에서 theta = 1/a, theta/(1-theta) = 1/(a-1) 이므로 u_a < 1/(a-1), 즉 w = u_a (a-1) < 1.
(c) 항등식 (u = u_a 의 정의식을 w = u (a-1) 로 다시 쓴 것):

    1 + w - (1+w)^2/(a u_a) = log u_a.                                                                                  (2.1)

확인: (1+w)^2/(a u) = (1-u)^2/(a u) + 2(1-u) + a u, 여기서 1 + w = (1-u) + a u. 대조: s1_closed.py 끝 (a = 3, 4, 5, 8, 20 에서 잔차 1e-60).

### 2.2 준비: T 의 전개

[E] (3.1): m = eps/((1 - xi'(p)) t), beta = (t - m)/eps, E - h = beta (xi(1) - xi(p)) + m - xi'(p) t, T = (1/2) log(t/m) - (1/2) beta (E - h).
1 - xi'(p) = rho + v_a eps + O(eps^2) (p^(b-1) 은 평탄), xi(1) - xi(p) = (1-rho) eps - v_a eps^2/2 + rho eps^2/x^2 + O(eps^3). 따라서 M = m/eps -> 1/(rho t_0), beta eps -> t_0,

    E - h = (t - m)[(1-rho) - v_a eps/2 + rho eps/x^2] + m - (1-rho) t + v_a eps t + O(eps^2) = eps [ 1/t_0 + v_a t_0/2 + rho t_0/x^2 ] + O(eps^2).

n_0 = x/(t_0 sqrt(rho)), Y_0 = n_0 + 1/n_0 으로 쓰면 (sqrt(rho)/x) Y_0 = 1/t_0 + rho t_0/x^2 이므로

    e_1 := lim (E - h)/eps = (sqrt(rho)/x) Y_0 + v_a t_0/2,     T = (1/2) log(x^2/eps) + Tt,   Tt|_(eps=0) = -log n_0 - 1/2 - 1/(2 n_0^2) - w/4.     (2.2)

([P] 보조정리 A 와 같다.) 또 y/sqrt(B) = n + 1/n 은 eps > 0 에서도 정확하다 (y = 1/m + B m, n = m sqrt(B)).

### 2.3 진술

축척 변수: k = p + kappa eps, nu = 1 - 2 kappa, y' = sqrt(B) Y', h' = h + eps eta, rho' = sqrt(eps v_a) r. L_0 = sqrt(w) + 1/sqrt(w) > 2.
정의역 D_c = { x 가 [x_-, x_+], kappa 가 [-1/2 + c, 1/2 - c], |Y'| <= 1/c, |eta| <= 1/c, |r| <= 1/c }.

**보조정리 D1.** c > 0 마다 eps_0, C 가 있어 eps <= eps_0 이면 D_c 위에서

    | Phi_eps - Phi_0 | <= C eps,     Phi_eps := T_red(E, y', k, h', rho') - T,

이고, D_c 중 |Y'| >= 2 + c, L_0 - r/sqrt(nu) >= 2 + c 인 부분에서는 Phi_eps - Phi_0 의 (kappa, Y', eta, r) 에 대한 2계까지의 모든 미분도 C eps 이하다. 여기서

    Phi_0 = (1/2) log nu + g(Y') - g(Y_0) + Th_1(L_0 - r/sqrt nu) - Th_1(L_0) + w/4 - (w/nu^2) [ 1/2 - (Y' - Y_0)/(w n_0) - (1+w) kappa/w - r sqrt(nu/w) - eta/(v_a t_0) ]^2,

g(Y) = Th_1(Y) - Y^2/2. (Y_0, n_0, w 는 eps = 0 의 값이다.)

### 2.4 증명

핵심: Phi_eps 는 Th_1(Y') + Th_1(mu/sqrt V) + R_eps 꼴이고, mu/sqrt(V) 와 R_eps 는 (eps, x, kappa, Y', eta, r) 의 함수로 eps = 0 까지 매끄럽게 (C^infty) 이어진다.
그러면 조밀 집합에서 R_eps - R_0 과 그 미분이 O(eps) 이고, Th_1 은 R 에서 국소 립시츠, (2, 무한대) 에서 매끄러우므로 진술이 나온다.
아래에서 "매끄럽다" 는 이 뜻이다. [P] 보조정리 A 에 의해 u, t, h, E, n, e_1(eps) := (E-h)/eps, Tt 가 매끄럽다.

(i) 기하. p - k^2 = eps nu_eps, nu_eps := nu - eps (1-kappa)^2 (p - k^2 = eps(p nu - kappa^2 eps), p = 1 - eps, nu + kappa^2 = (1-kappa)^2).
D_c 에서 eps_0 가 작으면 nu_eps >= c. s = eps nu_eps/p, (k/p)^j = (1 + kappa eps/p)^j 는 매끄럽고 eps = 0 에서 1.

(ii) g 와 F. b = x^2/eps^2, B = rho x^2/eps^2 + v_a - rho 이므로 sqrt(B)/(b-a) = eps be_1, be_1 := (1/x) sqrt(rho + eps^2 (v_a - rho)/x^2)/(1 - a eps^2/x^2),
a E/(b-a) = eps^2 be_2, be_2 := a E/(x^2 - a eps^2). 따라서 g = (y' - aE)/(b-a) = eps (be_1 Y' - eps be_2), 그리고

    g^2 b/rho = (x^2/rho) (be_1 Y' - eps be_2)^2  (매끄럽다. eps = 0 에서 Y'^2),     Th_B(y') = Th_1(Y') + (1/2) log B (정확).

(iii) v_1 = F - m_1 = E - g - m_1 ((1.1), F + g = E). sqrt(s) rho' = eps sqrt(nu_eps v_a/p) r 이므로

    v_1/eps = e_1(eps) - (be_1 Y' - eps be_2) - h ((k/p)^a - 1)/eps - (k/p)^a eta - (k/p)^(a-1) sqrt(nu_eps v_a/p) r

는 매끄럽고, eps = 0 에서 ((2.2), sqrt(rho)/x = 1/(n_0 t_0), a h_0 = lambda_0 = (1+w)/t_0, v_a t_0^2 = w 를 써서)

    v_1/eps |_0 = v_a t_0/2 - (Y' - Y_0)/(n_0 t_0) - a h_0 kappa - eta - sqrt(v_a nu) r = v_a t_0 [ 1/2 - (Y'-Y_0)/(w n_0) - (1+w) kappa/w - r sqrt(nu/w) - eta/(v_a t_0) ].   (2.3)

a_1 = v_1/s = (v_1/eps) p/nu_eps 도 매끄럽다.

(iv) a_2 = v_2/sqrt(s) = a c^(a-1) A_0 + [(a-1) c^(a-2) s - c^a] A_1/sqrt(s), A_1/sqrt(s) = sqrt(v_a) r sqrt(p/nu_eps) p^(-(a-1)/2). 매끄럽다 (c = k/sqrt p > 0).
여기가 [P] 의 "th 의 홀수 거듭제곱은 짝을 지어 나타난다" 의 정확한 내용이다: sqrt(s) 는 rho' 와 곱해져서만, 또는 (1.3) 의 s sig_12 a_1 a_2 처럼 짝수 번만 나온다.

(v) 넷째 이차형식. (1.3) 의 분자와 분모는 (s, a_1, a_2) 의 매끄러운 함수이고 분모는 rho v_a/4 이상 (eps_0 가 작으면). eps = 0 에서 a_1^2/sig_11(0) = 2 (v_1/eps)^2/(v_a nu^2),
(2.3) 을 넣으면 2 w [...]^2/nu^2. 이것의 절반이 Phi_0 의 마지막 항이다.

(vi) z 쪽 이차형식. h'^2/(al p^a) 는 매끄럽고 eps = 0 에서 h_0^2/al. rho'^2/(al a p^(a-1)) = eps (a-1) r^2 p^(1-a) 는 eps = 0 에서 0.

(vii) mu/sqrt(V) = [ a (h + eps eta)/p - (k/sqrt p) sqrt(v_a) r/sqrt(nu_eps) ] / sqrt(v_a p^(a-2)). 매끄럽고 eps = 0 에서 a h_0/sqrt(v_a) - r/sqrt(nu) = L_0 - r/sqrt(nu)
(a h_0/sqrt(v_a) = (1+w)/(t_0 sqrt v_a) = (1+w)/sqrt w). Th_V(mu) = Th_1(mu/sqrt V) + (1/2) log V.

(viii) 로그들. (1/2) log B + (1/2) log(p - k^2) - (1/2) log(x^2/eps) = (1/2) log rho + (1/2) log nu_eps + (1/2) log(1 + eps^2 (v_a - rho)/(rho x^2)). 발산하는 로그가 정확히 상쇄된다.
A_p - A_k^2 = (1-rho) p^(a-1) - (1-rho)^2 k^(2a-2) 는 매끄럽고 eps = 0 에서 (1-rho) rho > 0.

(ix) 합. Phi_eps = Th_1(Y') + Th_1(mu/sqrt V) + (1/2) log nu_eps + R'_eps, R'_eps 매끄러움. eps = 0 에서

    Phi_0 = Th_1(Y') + Th_1(L_0 - r/sqrt nu) + (1/2) log nu - Y'^2/2 - (w/nu^2)[...]^2 + K_0,
    K_0 = 1 + (1/2) log rho + (1/2) log v_a - (1/2) log((1-rho) rho) - h_0^2/(2 al) - Tt_0 = 3/2 + (1/2) log(a-1) - a h_0^2/(2(1-rho)) + log n_0 + 1/(2 n_0^2) + w/4.

a h_0^2/(1-rho) = (1+w)^2/(a u_a) = 1 + w - log u_a ((2.1)) 이므로 K_0 = 1 + (1/2) log w - w/2 + log n_0 + 1/(2 n_0^2) + w/4.
한편 Th_1(Y_0) = n_0^2/2 - log n_0 (Y_0 = n_0 + 1/n_0, n_0 < 1), Th_1(L_0) = w/2 - (1/2) log w 이므로 -g(Y_0) - Th_1(L_0) = 1 + log n_0 + 1/(2 n_0^2) - w/2 + (1/2) log w.
따라서 K_0 = -g(Y_0) - Th_1(L_0) + w/4, 진술의 Phi_0 과 같다. 끝.

주의. 이 증명은 T_red(기준점) = T 를 쓰지 않는다 (T 는 (2.2) 의 전개로만 들어간다). 실제로 T_red(기준점) - T 는 지수적으로 작다 ([P] 보조정리 R (i)).
대조: s2_limit.py. (a, rho, x) = (4, .6, .45), (3, .3, .35), 여덟 점 (|eta| 는 5 까지, |r| 은 1.5 까지), b = 10240, 163840, 2621440.
(Phi_eps - Phi_0)/eps 와 1계, 2계 미분의 차를 eps 로 나눈 값이 b 에 대해 안정적이다 (예: (4, .6, .45), 점 (-.2, .05, -.1, -.1): .436, .462, .468. 2계 미분: 19.5, 19.1, 19.0).

## 3. 보조정리 G: 전역 쌍대 상계 ([P] 의 D2 와 D3 를 유한한 eps 에서 한꺼번에)

### 3.1 진술

k (kappa) 를 고정한다. y_* = y, mu_* = a h/p (축소 모형의 기준 곱수), ta_* = Th_V'(mu_*), g_0 = (y - aE)/(b-a), 그리고

    ch = b/(rho (b-a)^2) - 1/(2B) > 0,                  c_h = (k/p)^a,   c_r = (k/p)^(a-1) sqrt(s),   c_mu = k/(sqrt(p) sqrt(p - k^2)),
    L_y = Th_B'(y) - g_0 b/(rho (b-a)),                 ga = -(b-a) L_y,
    C_h = ta_* a/p - h/(al p^a) + ga c_h,               C_r = -ta_* c_mu + ga c_r,       v_1^0 = E - g_0 - c_h h,
    Psi_eps(kappa) = 1 + Th_B(y) + Th_V(mu_*) + (1/2) log[(p-k^2)/(A_p - A_k^2)] - (1/2)[g_0^2 b/rho + h^2/(al p^a)] - ga v_1^0 + ga^2 Sig_11/2 - T.     (3.1)

**보조정리 G.** (a) (정확한 부등식) C_h >= 0 이라 하자. y' 실수, h' <= h, mu >= 2 sqrt(V), 그리고 C_r rho' <= 0 인 모든 (y', h', rho') 에서

    T_red(E, y', k, h', rho') - T <= Psi_eps(kappa) - (ch/2)(y' - y)^2 - C_h (h - h') - |C_r| |rho'|.                         (3.2)

(b) (극한) kappa 가 (-1/2, 1/2) 의 조밀 부분집합, x 가 [x_-, x_+] 에 있을 때 Psi_eps 는 eps = 0 까지 매끄럽게 이어지고

    Psi_0(kappa) = psi(kappa) = (1/2) log(1 - 2 kappa) + kappa + w kappa^2,     eps C_h -> t_0 > 0,     sqrt(eps) C_r -> -2 kappa t_0/sqrt(nu),     ch B -> 1/2.

따라서 kappa_1 < 0 < kappa_2 를 고정하면 eps_0, C, c > 0 이 있어 eps <= eps_0 일 때 kappa 가 kappa_1 또는 kappa_2 이면 (제약 h' <= h, kappa rho' >= 0, mu >= 2 sqrt V 아래)

    Phi_eps(kappa, Y', eta, r) <= psi(kappa) + C eps - c ( (Y' - Y_n)^2 + |eta| + |r| ),     Y_n = n + 1/n.                              (3.3)

rho' = 0 으로 두면 (U0 의 경우) 부호 조건 없이 kappa 의 조밀 구간 전체에서 (3.3) 이 (r 항 없이) 성립한다.

(3.3) 이 [P] 의 D3 다: 축척 변수가 어느 방향으로든 무한대로 가면 Phi_eps -> -무한대 이고, 조밀 집합을 벗어난 영역을 따로 볼 필요가 없다.
h - h' 가 O(1) 이면 |eta| = O(1/eps) 라서 Phi_eps <= -c/eps. |y'| < 2 sqrt(B) 인 가지도 (3.2) 에 들어 있다 (아래 (i)).

### 3.2 증명 (a)

(i) J(y') := Th_B(y') - y'^2/(4B) 는 R 에서 오목하고 C^1 이다: |y'| <= 2 sqrt B 에서 상수, 밖에서 J' = -sign(y') sqrt(y'^2 - 4B)/(2B) 는 감소. 따라서
Th_B(y') <= y'^2/(4B) + J(y) + J'(y)(y' - y), J'(y) = Th_B'(y) - y/(2B).
(ii) Th_V 는 [2 sqrt V, 무한대) 에서 오목: Th_V(mu) <= Th_V(mu_*) + ta_* (mu - mu_*). mu - mu_* = a (h' - h)/p - c_mu rho' 는 자료의 일차식.
(iii) (1.4): Q_red >= g^2 b/rho + h'^2/(al p^a) + rho'^2/(al a p^(a-1)) + v_1^2/Sig_11, v_1 = v_1^0 - sg, sg := (y' - y)/(b-a) + c_h (h' - h) + c_r rho'.
(iv) y' 의 이차식: y'^2/(4B) - (y' - aE)^2 b/(2 rho (b-a)^2) = [y 에서의 값] + [y/(2B) - g_0 b/(rho (b-a))](y' - y) - (ch/2)(y' - y)^2.
h'^2 = h^2 + 2h (h' - h) + (h' - h)^2 이고 (h' - h)^2 과 rho'^2 의 항은 0 이하라 버린다. 모으면

    T_red - T <= [Psi_eps 의 처음 다섯 항 - T] + L_y (y' - y) + (ta_* a/p - h/(al p^a))(h' - h) - ta_* c_mu rho' - (v_1^0 - sg)^2/(2 Sig_11) - (ch/2)(y' - y)^2.

(v) 일차항 = -ga sg + C_h (h' - h) + C_r rho' (ga 의 정의가 y' - y 의 계수를 맞춘다). 가정에서 뒤의 두 항은 -C_h (h - h') - |C_r||rho'| 이고,
sup_sg [ -ga sg - (v_1^0 - sg)^2/(2 Sig_11) ] = -ga v_1^0 + ga^2 Sig_11/2. 끝.

### 3.3 증명 (b)

2.4절의 기호로: ga eps = (x^2/rho)(be_1 Y_n - eps be_2) - M (x^2 - a eps^2) 는 매끄럽고 eps = 0 에서 x Y_0/sqrt(rho) - x^2/(rho t_0) = n_0 t_0 (n_0 + 1/n_0) - n_0^2 t_0 = t_0.
v_1^0/eps 는 (2.3) 에서 Y' = Y_n, eta = r = 0: 극한 v_a t_0 A, A := 1/2 - (1+w) kappa/w. Sig_11/eps^2 -> v_a nu^2/2.
(3.1) 의 처음 다섯 항 - T 는 Phi_eps(기준점) + (1/2) v' M^(-1) v (기준점) 이고 2.4절에 의해 매끄러우며 극한은 (1/2) log nu + w/4 - (w/nu^2) A^2 + (w/nu^2) A^2. 따라서

    Psi_0 = (1/2) log nu + w/4 - t_0 v_a t_0 A + t_0^2 v_a nu^2/4 = (1/2) log(1 - 2kappa) + w/4 - w/2 + (1+w) kappa + w (1 - 2 kappa)^2/4 = psi(kappa).

eps C_h = eps (유계) + (eps ga)(k/p)^a -> t_0. sqrt(eps) C_r = [ -ta_* k/sqrt(p nu_eps) + (eps ga)(k/p)^(a-1) sqrt(nu_eps/p) ] -> t_0 (nu - 1)/sqrt(nu) = -2 kappa t_0/sqrt(nu)
(ta_* -> Th_1'(L_0)/sqrt(v_a) = sqrt(w)/sqrt(v_a) = t_0). ch B = B b/(rho (b-a)^2) - 1/2 -> 1/2.
(3.3): (3.2) 에서 (ch/2)(y'-y)^2 = (ch B/2)(Y' - Y_n)^2, C_h (h - h') = (eps C_h)|eta|, |C_r||rho'| = |sqrt(eps) C_r| sqrt(v_a) |r|, 그리고 kappa 가 0 이 아니면 eps_0 가 작을 때 C_r 의 부호는 -kappa 의 부호. 끝.

대조: s3_global.py, (a, rho, x) = (4, .6, .45), (3, .3, .35), (8, .8, .4), b = 2560, 40960.
(i) (Psi_eps - psi)/eps 는 kappa 가 -.45 ~ .45 에서 .15 ~ 3.5 로 유계. eps C_h = .69 (t_0 = .699), sqrt(eps) C_r = -.366 (kappa = .2, 예측 -.361).
(ii) 제약 집합에서 T_red 는 오목이라 (Th_B(y') - g^2 b/(2 rho) 는 y' 에 대해 오목, Th_V(mu) 는 제약 안에서 오목) 국소 최대가 전역 최대다. SLSQP 로 찾은 최대점은 모두
eta = 0, r = 0, |dY| <= .11 이고 값은 Psi_eps 보다 3.7e-3 ~ 3.5e-2 작다 (예: (3, .3, .35), b = 40960, kappa = -.2: 최대 -3.3643e-3, psi = -3.3645e-3, Psi_eps = +7.4e-4).
(iii) 멀리 흩은 무작위 점 (h - h' 가 1000 까지, |r| 이 1000 까지, |y'| < 2 sqrt B 포함) 중 제약을 만족하는 것 (kappa = -.2 에서 약 1만 1천 개, kappa = +.2 에서는 mu >= 2 sqrt V 때문에 23 ~ 272 개) 에서 T_red - T <= Psi_eps 위반 없음.

### 3.4 정확한 모형으로 옮기기와 (C3) 의 U1, U2

[P] 보조정리 R (ii) 를 다시 확인했다: S = S_a + S_g, 양의 준정부호 블록 행렬은 S_g <= (1 + th_0) S_g^(tau tau) (+) (1 + 1/th_0) S_g^(zz), th_0 = p^(b/2),
S_g^(zz) 의 성분은 (rho/b) p^b, rho p^(b-1/2), rho b p^(b-1), rho p^(b-1) 이라 노름이 C b p^(b-1) 이하, 독립 합의 역이차형식은 하합이므로

    Q >= min_sig [ Q_red^(th_0)(E, y'; (h', l', rho') - sig) + |sig|^2/del_2 ],   del_2 <= C b p^(b/2 - 1),

(옮긴 z 쪽 자료 (h'', l'', rho'') 는 오일러 관계 l'' sqrt p = a h'' 를 만족해야 한다. Q_red^(th_0) 는 g(tau) 와 d_e g(tau) 의 분산을 (1 + th_0) 배 한 것).

**따름정리 G'.** kappa_1 = -kappa_a, kappa_2 = 1/5 (psi(kappa_i) < 0) 에 대해 U_i - T <= psi(kappa_i) + C eps + C b^C p^(b/2), i = 1, 2. 따라서 eps_0 가 작으면 U_1, U_2 < T.

증명. 정확한 T 에 3.2절의 (i), (ii) 를 정확한 자료로 적용한다 (Th_v(mu) <= Th_V(mu) + (v - V)/(2V): d Th_v/dv = t^2/2 <= 1/(2v). 제약 mu >= 2 sqrt v 는 mu >= 2 sqrt V 를 준다.
부피 항의 xi'(p) - xi'(k)^2 과 A_p - A_k^2 의 비는 1 + O(p^(b-1))). Q 는 위 하합으로 바꾼다. (iii)-(v) 를 옮긴 자료 (h'', rho'') 에 적용하면 (g 의 분산이 바뀌어 ch, L_y, ga 가
상대 오차 p^(b/2) 만큼 달라질 뿐이다), 일차항을 정확한 자료에서 옮긴 자료로 바꾸는 데 드는 값은 Lip |sig|, Lip <= ta_* (1/sqrt p + c_mu) + C_h + |C_r| <= C/eps.
제약 h' <= h, kappa rho' >= 0 은 h'' <= h + |sig|, kappa rho'' >= -|kappa||sig| 가 되어 같은 Lip |sig| 에 들어간다. max_sig [Lip |sig| - |sig|^2/(2 del_2)] = Lip^2 del_2/2 <= C b^2 p^(b/2). 끝.

남는 것: 없음 ([P] 보조정리 A 와 [E] 의 정의만 쓴다). k 의 범위에 대해서는 0절 (F2).

## 4. U0: 접점 근처를 포함한 전체 (보조정리 K)

U0 는 k 가 [k_1, k_2], y' 실수, h' 실수, l' >= 2 sqrt(p v), c(h', l'/sqrt p) >= 0 에서 T(E, y', k, h', l', 0) 의 sup. 3절의 상계는 O(eps) 만큼 헐거워서 kappa 가 0 근처일 때 못 쓴다.
정확한 모형에서 기준점에 정확히 닿는 상계를 만든다.

### 4.1 구성

th := (beta - b_0)/b_0 (eps_0 가 작으면 beta eps -> t_0 이고 b_0 는 유계라 th > 0). 라그랑주 함수

    Lam(k; y', h', l') := T(E, y', k, h', l', 0) + th c(h', l'/sqrt p).

제약 집합에서 T <= Lam. Lam 의 Th 항을 접선으로 누른다 (y 와 lambda 에서. l' >= 2 sqrt(pv) 가 제약이라 Th_v 의 오목성을 쓸 수 있다):

    Mj(k; y', h', l') := [T 의 부피 항과 상수] + y'^2/(4B) + J(y) + J'(y)(y' - y) + (1 + th)[Th_v(lambda) + t (l'/sqrt p - lambda)] - (1/2) d' S_k^(-1) d - (th/2) q(h', l') + th [1/2 + (1/2) log(p/xi'(p))],

d = (E, y', 0, h', l' z^) 는 쌍의 자료, q 는 c 의 이차형식. Mj 는 (y', h', l') 의 이차 다항식이고 제약 집합에서 T <= Lam <= Mj.
이차 부분은 음의 정부호다: d' [S^(-1) - e_y e_y'/(2B)] d 에서 S_yy = 1 + B < 2B 이므로 S^(-1) - e_y e_y'/(2B) 가 양의 정부호이고, th q >= 0.

    W(kappa) := max_{(y', h', l') 가 R^3} Mj(p + kappa eps; .) - T    (닫힌 꼴: 이차식의 최대).

**보조정리 K.** (a) (정확한 항등식) W(0) = 0, W'(0) = 0. (b) kappa 가 [-1/4, 1/4] 에서 || W - psi ||_(C^2) <= C eps. [(b) 의 증명은 보조정리 P 에 기대고, P 는 개요 수준이다.]
(c) 따라서 kappa_a 가 psi < 0 on [-kappa_a, 0) 이고 kappa_a <= 1/4 이면, eps_0 가 작을 때 k_1 = p - kappa_a eps, k_2 = p + eps/5 에 대해 U0 <= T.

### 4.2 증명 (a)

[E] 명제 3.2 와 그 증명: 기준 자료에서 원천은 l = beta f(tau) + w x.grad f(tau) + (b_0 - beta) f(z) + (t z/p - s x).grad f(z), x 는 z 와 수직. -d'S^(-1)d/2 의 자료 성분에 대한
편미분은 원천의 그 계수에 음의 부호를 붙인 것이므로, k = p 에서
d_y' T = Th_B'(y) - m = 0, d_l' T = Th_v'(lambda)/sqrt p - t/sqrt p = 0, d_h' T = beta - b_0, 그리고 d_h c = -b_0, d_lambda c = 0.
따라서 grad Lam (k = p, 기준점) = (0, beta - b_0 - th b_0, 0) = 0. Mj 는 기준점에서 Lam 에 접하는 오목 이차식이므로 k = p 에서 최대점은 기준점이고
W(0) = Lam(p; 기준점) - T = T(E, y, p, h, l, 0) + th c(h, lambda) - T = 0 ([E] (3.4)). 포락선 정리로 W'(0) = eps d_k Mj(k; 기준점) = eps d_k T(E, y, k, h, l, 0)|_(k=p) = 0 ([E] 명제 3.2).

### 4.3 보조정리 P (오일러 좌표) 와 증명 (b)

오일러 좌표: F = f_a(tau), G = g(tau), D_tau = d_e f(tau), H_a = f_a(z), H_g = g(z), D_z = d_x^ f(z). 자료와는 E = F + G, y' = aF + bG, h' = H_a + H_g, sqrt(p) l' = a H_a + b H_g 로 일대일.
hg := H_g/sd, sd^2 = (rho/b) p^b.

**보조정리 P.** |kappa| <= 1/4 에서, 좌표 (F, G, D_tau, H_a, D_z; hg) 로 쓴 정확한 공분산은 (S_red (+) 1) + Eh 이고, S_red 는 축소 모형의 5x5 공분산 (역이차형식이 Q_red),
Eh 의 성분은 kappa 에 대한 2계 미분까지 C b^C (k^2/p)^(b/2 - 2) <= C b^C e^(-x^2/(5 eps)) 이하, || S_red^(-1) || <= C eps^(-2) 이고 S_red 의 성분의 kappa 미분은 2계까지 C/eps 이하.
따라서 Q = Q_red(F, G, D_tau, H_a, D_z) + hg^2 + (이차형식, 계수가 C^2(kappa) 에서 C b^C e^(-x^2/(5 eps)) 이하. 변수는 (F, G/sqrt(rho/b), D_tau, H_a, D_z, hg)).

증명 개요. g 의 공분산에서 Eh 에 들어가는 것: Cov(G, H_g)/sd = sqrt(rho/b) (k^2/p)^(b/2), Cov(D_tau^g, H_g)/sd = sqrt(rho b) k^(b-1) r p^(-b/2) (r = sqrt(p - k^2)),
Cov(G, D_z^g) = rho k^(b-1) r/sqrt p, Cov(D_tau^g, D_z^g) = -rho k^b/sqrt p + rho (b-1) k^(b-2) r^2/sqrt p, Var D_z^g = rho p^(b-1), Cov(H_g, D_z^g) = 0.
(k^2/p)^(b/2) = (1-s)^(b/2) <= exp(-b s/2), b s = x^2 nu_eps/(eps p) >= x^2/(2 eps)(1 - o(1)) (nu >= 1/2). kappa 미분은 인자 b eps 또는 eps/r 을 낼 뿐이다.
S_red^(-1) 의 노름: Q_red = g^2 b/rho + H_a^2/(al p^a) + D_z^2/(al a p^(a-1)) + v'M^(-1)v 이고 (1.3) 에서 || M^(-1) || <= C/s^2. 역행렬의 섭동은 노이만 급수. 끝.
[틈, 작음: 성분별 2계 미분 상계를 줄 단위로 적지 않았다.] 대조: s7_euler.py (무작위 자료 40개씩. b = 2560 에서 |Q - Q_red - hg^2|/(1 + Q_red) 는 kappa = -.25, 0, .25 에서 3e-8, 9e-6, 2e-3,
b = 10240 에서 1e-15, 9e-11, 7e-6. 눈금 b (k^2/p)^(b/2) 와 같이 줄어든다).

(b) 의 증명. 오일러 좌표와 축척 변수 (Y', eta_a = (H_a - H_a^기준)/eps, hg) 로 Mj 를 쓴다. q = H_a^2/(al p^a) + hg^2 (정확. 한 점에서 f_a(z) 와 g(z) 는 독립).
l'/sqrt p = (a H_a + b sd hg)/p 이므로 hg 의 일차 계수는 (1 + th) t b sd/p, 지수적으로 작다. 보조정리 P 에 의해

    Mj = Mj_red(kappa; Y', eta_a) - (1 + th) hg^2/2 + (계수가 C^2(kappa) 에서 지수적으로 작은 (Y', eta_a, hg) 의 이차 다항식),

Mj_red 는 Q 를 Q_red 로 바꾼 것. Mj_red 의 계수는 2.4절과 같은 이유로 (eps, x, kappa) 에 대해 eps = 0 까지 매끄럽다 (th eps 는 매끄럽고, th q 의 eta_a^2 계수는 th eps^2/(al p^a) = O(eps)).
eps = 0 에서 (Phi_0 에 r = 0 을 넣고, g 대신 접선을 쓰고, th c 의 일차항 -th b_0 eps eta -> -t_0 eta 를 더한 것):

    Mj_0 = (1/2) log nu + w/4 - (Y' - Y_0)/n_0 - (Y' - Y_0)^2/4 - t_0 eta - (w/nu^2)[ A - (Y' - Y_0)/(w n_0) - eta/(v_a t_0) ]^2,   A = 1/2 - (1+w) kappa/w.

헤세 행렬은 -diag(1/2, 0) - (2w/nu^2) be be', be = (1/(w n_0), 1/(v_a t_0)), 음의 정부호 (be 의 둘째 성분이 0 이 아니다). eta 에 대해 먼저 최대화하면 (sg = eta/(v_a t_0), t_0 eta = w sg)
-wA + (Y'-Y_0)/n_0 + w nu^2/4, 남는 Y' 의 식은 -(Y'-Y_0)^2/4, 최대 0. 따라서 max Mj_0 = (1/2) log nu + w/4 - wA + w nu^2/4 = psi(kappa).
이차식의 최대값은 계수의 매끄러운 함수 (헤세 행렬이 고르게 정부호) 이므로 W_red := max Mj_red - T 는 매끄럽고 W_red|_(eps=0) = psi, 그리고 W - W_red 는 C^2 에서 지수적으로 작다. 끝.

### 4.4 증명 (c)

psi'' = -2/(1 - 2 kappa)^2 + 2w <= -(1 - w) 는 (1 - 2kappa)^2 <= 2/(1+w), 즉 kappa >= -kappa_0, kappa_0 := (sqrt(2/(1+w)) - 1)/2 > 0 에서 성립한다.
(b) 로 [-kappa_0, 1/4] 에서 W'' <= -(1-w)/2 (eps_0 가 작으면), (a) 로 W(0) = W'(0) = 0 이므로 거기서 W(kappa) <= -(1-w) kappa^2/4 <= 0.
[-kappa_a, -kappa_0] 에서는 W <= psi + C eps <= max psi + C eps < 0. 제약 집합에서 T(E, y', k, h', l', 0) - T <= W(kappa) 이므로 U0 <= T. 끝.

대조: s4_contact.py (정확한 6x6 공분산, b = 2560, 40960, 655360, (a, rho, x) 세 벌). W(0) = 1e-50 (u 의 이분법 정밀도), 최대점과 기준 자료의 상대 차 1e-70 이하,
W'(0) = -1.3e-16 (차분 폭 1e-8 의 3계 항 -8 d^2/6 과 같다), W''(0) = -.82657 (b = 40960, a = 4), psi''(0) = -.82713, 차/eps = .96, .25, .05.
W(kappa) 는 kappa 가 -.25 ~ .25 (0 제외 열 점) 에서 모두 음수이고 psi 와의 차는 b = 2560 에서 1.5e-3 이하, b = 655360 에서 1.5e-4 이하 (kappa = +-.003 에서 W/kappa^2 = -.41, -.42).

## 5. (C1): 보조정리 C

### 5.1 Subag 의 함수와의 대응 (정확한 식)

순수 a-스핀 f_a (공분산 al (x.y)^a/N) 를 반지름 sqrt(p) 의 구에서 본다. sig = z/sqrt(p), H(sig) := N f_a(sqrt(p) sig)/sqrt(al p^a) 는 Subag 의 H_N (공분산 N (sig.sig')^a) 이다.
값 H_a = f_a(z) 는 u = H_a/sqrt(al p^a), 겹침은 r = q/p. 곱수는 오일러 관계로 lambda_a = a H_a/p 이고 lambda_a/sqrt(V) = u sqrt(a/(a-1)), Th_1 = Omega (Subag (3.2)).
순수 모형의 쌍 지수 (자료: 두 점의 값 H_a, 평면 안 접선 미분 0. 4x4 공분산) 는

    1 + 2 Th_V(lambda_a) + (1/2) log[(p^2 - q^2)/(A_p^2 - A_q^2)] - (1/2)(u, u) Sig_U(r)^(-1) (u, u)' = Psi_a(r, u, u)        (Subag 식 (eq:Psi), 소스 365행),

(2 Th_V = 2 Omega + log(a-1) + log((1-rho) p^(a-2)), 로그들이 모여 log(a-1) + (1/2) log((1-r^2)/(1-r^(2a-2))).) 한 점 지수는 c_a(H_a) = 1/2 + Th_V(lambda_a) + (1/2) log(p/A_p) - H_a^2/(2 al p^a) = Theta_a(u). 따라서

    L1^순수(q) := 쌍 지수 - 2 c_a = Psi_a(r, u, u) - 2 Theta_a(u) = Q_a^u(r) = (1/2) log[(1-r^2)/(1-r^(2a-2))] + u^2 (r^a - r^(2a-2))/D_2(r),   D_2 = 1 - r^(2a-2) + (a-1) r^(a-2)(1 - r^2)   (Subag (64)).

순수 모형의 원천은 al_s (f(sig_1) + f(sig_2)) + ga_s (d_e1 f(sig_1) + d_e2 f(sig_2)) (e_i 는 평면 안에서 상대 점을 향한 단위 접선) 이고, 두 조건 (값 u, 접선 미분 0) 을 풀면

    al_s = u D_1/D_2,   ga_s sqrt(1-r^2) = -u r^(a-1) (1-r^2)/D_2,   D_1 = 1 - r^a + (a-1) r^(a-2)(1-r^2),   이차형식 = 2 u al_s = 2 u^2 D_1/D_2.          (5.1)

우리 자료의 u: u^2 = H_a^2/(al p^a), eps -> 0 에서 h_0^2/al = (1+w)^2/(a u_a). 이것이 E_0(a)^2 이다: Theta_a(u) = 1/2 + (1/2) log(a-1) - u^2/2 + Th_1(u sqrt(a/(a-1))) 에 넣으면
u sqrt(a/(a-1)) = L_0 이고 (2.1) 로 Theta_a = 0. Subag 에 의해 E_0(a) < u_th(a) = sqrt(2 (a-1) log(a-1)/(a-2)).
대조: s5_c1.py. (i) 4x4 로 직접 만든 순수 쌍 지수 - 2 c_a - Q 는 1e-60 이하, (5.1) 도 같다. (ii) 정확한 혼합 모형의 L1 과 Q_a^u(q/p) 의 차는 b = 2560 (a=4) 에서
r 이 +-.3 ~ +-.99 일 때 3e-12 ~ 2e-10, r = .999999 에서 1e-8. u = 1.794085 (E_0(4) = 1.794085), u_th = 1.815444.

### 5.2 순수 모형의 부등식: sup Q/r^2 < 0

**보조정리 C1.** |u| < u_th(a) 이면 r 이 [-1, 1], r != 0 에서 Q_a^u(r) <= -c(a, u) r^2, c > 0 (r = +-1 은 극한값. a 가 홀수이고 r -> -1 이면 -무한대).

증명 (Subag 보조정리 6 의 3부, 즉 Q^(u_th)(r) <= 0 on [0,1], 를 쓴다. 그 증명의 a <= 10 부분은 컴퓨터 계산이다).
g_0(r) = (r^a - r^(2a-2))/D_2(r) 는 [0, 1] 에서 0 이상, 증가 (Subag (x1)), Q^u = Q^(u_th) - (u_th^2 - u^2) g_0.
r 이 (0, r_0], r_0 := min(1/2, 9/(64 u_th^2)): (1/2) log[(1-r^2)/(1-r^(2a-2))] = -(1/2) log(1 + r^2 + ... + r^(2a-4)) <= -(1/2) log(1 + r^2) <= -(7/16) r^2,
g_0 <= r^a/D_2 <= r^3/(1-r^2) <= (4/3) r^3 (D_2 >= 1 - r^(2a-2) >= 1 - r^2), 따라서 Q <= -(7/16) r^2 + (4/3) u_th^2 r^3 <= -r^2/4.
r 이 [r_0, 1]: Q^u <= -(u_th^2 - u^2) g_0(r_0) <= -(u_th^2 - u^2) g_0(r_0) r^2.
r < 0, a 짝수: Q 는 짝함수. r < 0, a 홀수: r^a - r^(2a-2) < 0, D_2 > 0 이므로 Q <= -(1/2) log(1 + r^2) <= -(log 2/2) r^2. 끝.
(상수는 작다: a=4 에서 (u_th^2 - u^2) g_0(r_0) = 2.5e-7. 실제 sup Q/r^2 는 Q(1) = -.0128 (a=4), -.00337 (a=3), -.0248 (a=5). s5_out.txt (iv).)

### 5.3 정확한 모형의 한쪽 상계 (끝 q -> +-p 포함)

u' := H_a/sqrt(al p^a), H_a = (b h - p lambda)/(b - a), H_g = (p lambda - a h)/(b - a), hg = H_g/sd. 한 점에서 f_a(z), g(z) 가 독립이므로 c 의 이차형식은 정확히 u'^2 + hg^2 이고

    L1(q) = (1/2) log[ (1 - r^2)/(1 - (xi'(q)/xi'(p))^2) ] - Q_쌍/2 + u'^2 + hg^2      (정확. Th_v(lambda) 와 상수는 상쇄).                         (5.2)

hg^2 <= C b p^b ([E] 의 한 점 원천 b_0 f(z) + (t/p) z.grad f(z) 로 H_g = rho p^b (b_0/b + t/p)).
부피: |q| <= p 에서 p^(b-1) +- q^(b-1) >= 0 이므로 xi'(p) +- xi'(q) >= A_p +- A_q, 즉 xi'(p)^2 - xi'(q)^2 >= A_p^2 - A_q^2 이고 1 - (xi'(q)/xi'(p))^2 >= (1 - r^(2a-2))(1 + C p^(b-a))^(-2).
이차형식은 르장드르 하계 Q_쌍 >= 2 <l, d> - N Var(l[f]) 를 자료의 임의의 일차 범함수 l 에 쓴다. H_a[x] := (b f(x) - x.grad f(x))/(b-a) 는 g 를 죽이고 f_a 에서는 f_a(x) 다.

    l := al' (H_a[z] + H_a[z']) + ga' (d_e f(z) + d_e' f(z')),   (al', ga') 는 값 u' 에 대한 순수 원천 (5.1) (우리 눈금으로 al' = al_s/sqrt(al p^a), ga' = ga_s sqrt(p)/sqrt(al p^a)).

l[f_a] 는 순수 원천이라 2 <l, d> - N Var(l[f_a]) = 2 u'^2 D_1/D_2, 그리고 l[g] = ga' (d_e g(z) + d_e' g(z')). 따라서 (5.2) 와 합쳐

    L1(q) <= Q_a^(u')(r) + (1/2) ga'^2 N Var(d_e g(z) + d_e' g(z')) + C b p^(b-a).                                                   (5.3)

오차항: ph(th) := g(sqrt(p)(cos th, sin th)), 공분산 (rho/b) p^b cos^b(th - th'), N Var ph'' = (rho/b) p^b (3b^2 - 2b) <= 3 rho b p^b. z' 가 각 vth (cos vth = r) 에 있으면
d_e g(z) + d_e' g(z') = (ph'(0) - ph'(vth))/sqrt(p).
- r 이 (0, 1): = -(1/sqrt p) (ph'' 의 0 부터 vth 까지의 적분), N Var <= vth^2 3 rho b p^(b-1), vth <= (pi/2) sqrt(1-r^2), |ga_s| sqrt(1-r^2) <= |u'| ((5.1), D_2 >= 1 - r^2).
  오차 <= C b p^(b-a) u'^2, r -> 1 까지 고르다. (수치: b = 2560, a = 4 에서 r = .999999 일 때 l'S_g l = 5e-7. s5_out.txt (iii).)
- r < 0, b 짝수, a 짝수: f 가 짝함수라 L1(q) = L1(-q). 위로 돌아간다.
- r < 0, a 홀수 (b 짝수): l = al_0 (H_a[z] + H_a[z']) 로 Q_쌍 >= 2 u'^2/(1 + r^a) >= 2 u'^2 (오차 없음). (5.2) 로 L1 <= -(1/2) log(1 + r^2 + ... + r^(2a-4)) + C b p^(b-a) <= -(log 2/2) r^2 + C b p^(b-a).
- r < 0, a 짝수, b 홀수: N Var <= 4 rho p^(b-1), |ga_s| <= |u'|/sqrt(1-r^2) 로 오차 <= C p^(b-a)/(1 - r^2). 1 - r^2 >= p^((b-a)/2) 이면 작다. 그 안쪽은 5.5절.

### 5.4 q = 0 근처와 결론

[E] 명제 3.3: L1(0) = L1'(0) = 0 (정확). |q| <= p/2 에서는 두 점의 오일러 좌표 (H_a, hg, 접선 미분) 로 보조정리 P 와 같은 섭동을 한다: g 의 두 점 사이 상관은 r^b <= 2^(-b),
접선 미분의 g 부분은 분산 rho p^(b-1), 순수 4x4 공분산은 |r| <= 1/2 에서 고르게 가역 (D_2 >= 1 - r^2). 그러면 de(q) := L1(q) - Q_a^(u')(q/p) 는 C^2[-p/2, p/2] 에서 C b^C p^(b/2) 이하이고
de(0) = de'(0) = 0 (Q(0) = Q'(0) = 0) 이므로 |de(q)| <= C b^C p^(b/2) q^2. [틈, 작음: 보조정리 P 의 두 점 판을 개요로만 적었다.]

**보조정리 C (결론).** a, b 가 둘 다 짝수이거나 a 가 홀수 (b 짝수) 이면, eps_0 가 작을 때 0 < |q| < p 에서 L1(q) <= -c q^2 < 0.
증명. |u'| -> E_0(a) < u_th 이므로 C1 의 상수가 고르다. |q| <= p/2 는 5.4, 나머지는 (5.3) 과 5.3절의 경우 나눔. 끝.
기대는 것: Subag 보조정리 6 의 3부 (a <= 10 은 컴퓨터 계산), 5.4 의 섭동 개요.

### 5.5 a 짝수, b 홀수: 맞은편 띠 [틈]

f_a(-x) = f_a(x), g(-x) = -g(x). z 가 f|S_p 의 임계점 (값 h, 곱수 lambda) 이면 -z 에서 f(-z) = H_a - H_g, grad f(-z) = lambda (-z) + 2 grad g(z).
접선 성분 2 grad_T g(z) 는 성분마다 분산 4 rho p^(b-1)/N 인 가우스 벡터라서, -z 에서 de = 2 (lambda - Hess)^(-1) grad_T g(z) 만큼 떨어진 곳에 임계점 z' 가 있다 (1차 근사).
|de|^2 -> 4 rho p^(b-1) m_2, m_2 = (1/N) tr (lambda - Hess)^(-2) = t^2/(1 - v t^2). 즉 1 - r^2 = |de|^2/p = tt_* p^(b-a), tt_* = 4 rho t^2 p^(a-2)/(1 - v t^2).
짝 z' 의 g 값은 -H_g + grad_T g(z).de = -H_g + 2 rho p^(b-1) t (1 + o(1)) ((1/N) tr (lambda - Hess)^(-1) = t). L1 의 자료는 g(z') = +H_g = rho p^b (b_0/b + t/p) 를 요구하므로
맞춰야 할 양은 2 rho p^(b-1) t 대신 2 H_g = 2 rho p^(b-1) t (1 + p b_0/(b t)): 상대 어긋남 em = p b_0/(b t).
이차형식 S = 2 sum g_j^2/ka_j 의 상대 값을 em 만큼 옮기는 큰 편차 비용은 (겹침 |de|^2 을 자유롭게 두고) em^2 m_1^2/(4 m_2) = em^2 (1 - v t^2)/4. 그래서

    sup_띠 L1 = -(1 - v t^2)(p b_0/(b t))^2/4 (1 + o(1)).      (어림. 증명 아님.)

대조: s8c_max.py (s8c_out.txt). (a, rho, x, b): 최대 L1 x b^2 대 예측.
(4, .6, .45, 2561): -1.7468 대 -1.7513. (4, .6, .45, 40961): -1.7510 대 -1.7513. (4, .3, .25, 2561): -1.7525 대 -1.7485. (6, .5, .3, 10241): -12.432 대 -12.447.
(8, .8, .4, 10241): -38.456 대 -38.525. (10, .5, .4, 10241): -84.86 대 -85.07. 띠의 중심도 맞는다 (2.8367 대 2.8360). b 가 짝수 (2560) 이면 띠가 없고 L1 = Q(1) = -.01285.
띠 밖 (1 - r^2 이 tt_* p^(b-a) 보다 훨씬 작으면 L1 -> -무한대, 훨씬 크면 Q(1)) 은 s8_out_4_2561.txt.

뜻: (C1) 은 a 짝수, b 홀수에서도 수치로는 성립하지만 (b_0 > 0 이면 띠의 최대가 음수), 순수 모형과의 비교로는 증명되지 않는다.
필요한 것: 띠 안에서 (5.2) 의 Q_쌍 과 부피 항을 직접 전개하는 보조정리 (E1 과 비슷한 종류의 계산). [틈]
또 이 경우 2차 모멘트 논법에서 쓰는 L1 의 여유는 b^(-2) 정도뿐이다.

## 6. 요약

| 항목 | 상태 | 기대는 것 |
|---|---|---|
| D1 (극한, C^2) | 증명 (2절) | [P] 보조정리 A ((2.1)-(2.2) 로 틈 일부를 닫음) |
| D2 + D3 (보조정리 G, U1, U2) | 증명 (3절). 축소 모형에서 유한 eps 의 정확한 부등식, 정확한 모형은 R (ii) 로 | [P] 보조정리 A, R (ii) (다시 확인) |
| U0 (보조정리 K) | (a), (c) 증명. (b) 는 보조정리 P 의 성분별 C^2 상계가 개요 | [E] 명제 3.2, 보조정리 P |
| C1 (보조정리 C) | a, b 짝수 또는 a 홀수: 증명 (q = 0 근처 섭동은 개요). a 짝수 b 홀수: 띠에서 [틈] | Subag 보조정리 6 (컴퓨터 계산 포함), [E] 명제 3.3 |

kappa 의 넓은 범위: 필요 없다 (0절 F2). [P] 가 다루지 않은 것은 kappa 의 범위가 아니라 자료 (y', h', rho') 의 먼 영역이었고, 보조정리 G 가 그것을 닫는다.

## 7. 파일

- DC.md (이 문서)
- dc_lib.py: 닫힌 꼴 T_red, Phi_0, psi, 쌍대 상계 Psi_eps (33-family 의 fam.py, red.py, identities.py 를 읽기만 한다)
- s1_closed.py, s1_out.txt: (1.1)-(1.3), (2.1)
- s2_limit.py, s2_out.txt: 보조정리 D1 (값, 1계, 2계 미분)
- s3_global.py, s3_out.txt: 보조정리 G
- s4_contact.py, s4_out.txt: 보조정리 K (정확한 모형)
- s5_c1.py, s5_out.txt: (C1) 대응, (5.1), (5.3) 의 오차항, 보조정리 C1 의 상수
- s6_wide.py, s6_out.txt, s6_lim_out.txt: kappa 의 넓은 범위 (F2). s6_lim_out.txt 는 33-family/lim.py 의 출력
- s7_euler.py, s7_out.txt: 보조정리 P
- s8_oddb.py, s8_out_4_2561.txt, s8b_fine.py, s8b_out.txt, s8c_max.py, s8c_out.txt: a 짝수 b 홀수의 띠 (F1)
