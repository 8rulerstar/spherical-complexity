# m9_parsec: parity.tex (짝수 a, 홀수 b 의 (C1)) 원고 심사

대상: 33-family/paper/sections/parity.tex (393행) 과 넓힌 진술 (abstract.tex, intro.tex, c1.tex, assembly.tex).
원본 메모 x1_parity/PARITY.md 와 이전 심사 m8_parity 는 보지 않았다. 대상 파일은 건드리지 않았다.
표시: [확인] = 손 계산 또는 내 스크립트 실행으로 직접 확인. [추정] = 읽고 판단했으나 끝까지 계산하지 않음. [미확인] = 확인 못 함.

## 0. 결론

- parity.tex 의 식과 증명 단계에서 틀린 곳을 찾지 못했다 [확인: 아래 1절 전 항목을 손으로 다시 유도, 2절 수치 대조 위반 0건].
- b 홀수에서 (C0), (C2), (C3) 의 증명은 그대로 유효하다 [확인: 구조 논거 + grep + 수치 점검, 3절].
- [E] Prop 4.1 이 짝수 a, 홀수 b 에서 요구하는 (C1) 은 원고가 증명한 것과 글자 그대로 같다 [확인, 4절].
- 공개 전 필수 수정: 거짓 문장 1개 (수학에는 영향 없음). 5절.

## 1. 줄 단위 검산 (parity.tex)

| 곳 | 내용 | 판정 |
|---|---|---|
| :9-11 | H_g = rho p^b (b_0/b + t/p). p*lambda - a*h 를 (A-data) 로 전개해 (b-a) rho p^b (b_0/b + t/p) 가 됨을 손으로 확인 (p/t - t xi'(p) = p b_0 xi'(p) 사용) | [확인], 수치 잔차 1e-59 |
| :14-16 | hat t = t(1+e), K/(V hat t) = 4 gamma/((a-1) sigma), alpha a (a-1) p^a = V p^2 | [확인] |
| :24-27 (F2) | u_o^2 = 1 + v t^2 - 2 log t + log(p/xi'(p)) - hat g^2 | [확인], 수치 잔차 1e-60 |
| :55 | a-1 홀수, b-1 짝수로 xi'(q)/xi'(p) = -hat r | [확인] |
| :57-72 | 좌표, phi_a(th+pi) = phi_a, phi_g(th+pi) = -phi_g, 여섯 범함수 Y 와 자료 d = (H_a,H_a,H_g,H_g,0,0) | [확인] |
| :74-82 | 반사 T: Y1<->Y2, Y3<->Y4, Y5 -> -Y6. 부호가 바뀌는 조합의 자료가 0 이므로 3x3 으로 줄어듦 | [확인] |
| :84-98 | Var S_a, Var D_g, Cov(S_a,X) = c_a'(th)/2, Cov(D_g,X) = -c_g'(th)/2, Var X. 네 공분산을 하나씩 다시 계산 | [확인] |
| :100-112 | 조건부 평균 s*m, 조건부 분산 W_a + W_g, Q_2, (par-closed) | [확인]. 정의 (6x6 공분산) 와 294점 대조, 상대 오차 최대 3.4e-31 (60자리) |
| :120-151 보조정리 elem (a)-(f) | 전부 다시 유도. (b) 의 적분 표현, Var phi_g'' = (rho/b) p^b (3b^2-2b), (f) 의 항등식 x^a D_2 - a x^{2a-2} sigma = (1+x^a)(x^a - x^{2a-2}) | [확인], 무작위 1050점 위반 0 |
| :156-172 보조정리 out | 네 항의 한계, C_out 두 항 (4 rho a u^2 p^{b-a}/(1-rho), 4 H_a H_g/(alpha p^a)) | [확인], 격자 6336점 위반 0 |
| :173-181 | K_0, (par-outside): x >= 1/2, sigma >= K_0 p^{b-a} 이면 -c_1/4 + c_1/8 | [확인] |
| :185-232 보조정리 in | (i)-(iv). (iii) 의 1 - hat r^2 >= [(a-1) sigma + 4 gamma](1 - 2 b sigma - 2 gamma), (iv) 의 delta_W, delta_m, 마지막 부등식의 두 경우 | [확인], 3931점 위반 0 |
| :234-258 보조정리 const | zeta_0, lambda_o - lambda_V = -rho p^{b-2} t - rho p^{b-1} b_0 | [확인], 수치 일치 |
| :262-324 보조정리 model | (a) P_s(K), Upsilon(K_*,t) = 0. (b) 근의 부호. (c) d_s Upsilon, d_K Upsilon(K_1,s). (d) 7/16, y_0, 4/5, 7/20, 곱 49/1600, 적분 49/3200 | [확인], 무작위 3000쌍 위반 0. M/한계 의 비는 14.4 이상 (한계가 실제보다 14배 이상 느슨) |
| :325 | M(t(1+e)) = -(1-w_p)/4 e^2 (1+O(e)) | [확인] e<1e-3 에서 비 0.961~1.000 |
| :327-350 보조정리 band | E 의 각 항, epsilon_4 (1+K)^2 꼴, c_w, K_2, 두 경우 | [확인] |
| :353-371 명제 par-c1 | 아래 "덮음" 참조 | [확인] |

덮음: (-p, p) = [-p/2, p) 와 (-p, -p/2]. 앞은 |q| <= p/2 (lem:c1-zero + lem:c1-margin 의 짝함수성) 과 p/2 <= q < p (lem:c1-ends(a)).
뒤는 sigma >= K_0 p^{b-a} (par-outside, x >= 1/2 충족) 와 sigma <= K_0 p^{b-a} (lem:par-band). 경계 sigma = K_0 p^{b-a} 는 양쪽에 다 들어간다. 빈틈 없음 [확인].

가정 충족: lem:par-elem 의 가정 (H_a>0, H_g>0, 0<gamma<1, b>a) 은 (par-stand) 에서, lem:par-in 의 2 b sigma + 2 gamma <= 1/2 는 band 증명 첫 줄에서, lem:par-model 의 t <= s < 1/sqrt V 는 (d) 와 e <= (1-w_p)/4 에서 나온다 [확인].

상수 의존성: c_1 은 a 만, K_0 = 8 C_out/(c_1 p^{b-a}) 는 (a, rho) 와 u_o, H_a, H_g p^{-b} 의 한계로 유계. c' 과 w 는 (a, rho). C_4 는 delta 에 의존해도 되고 (R_0 를 나중에 고름), 최종 c 는 (a, rho) 만. b p^{b-a} <= e^{-R/2}/b^2 는 (F3) 의 j=3 에서 [확인]. n 에 대한 고름: 이 절은 n 을 직접 쓰지 않고 lem:c3-data 의 O(eps) 한계 (상수는 (a, rho, delta)) 로만 들어온다 [확인].

(F5) 주장 (lem:c1-ends(a), lem:c1-zero 가 홀짝을 쓰지 않음): c1.tex:145 (p^{b-1} +- q^{b-1} >= 0 은 |q| <= p 에서 홀짝 무관), c1.tex:202-216 ((c1-S2), tilde Delta, e_t 를 일반 q 로 다시 유도, |r| <= 1/2 에서 절댓값 한계만 사용) [확인]. e_t 는 x = -r, b 홀수에서 s m_g/sqrt p 와 일치 [확인].

## 2. 수치 검산 (원고 식만으로 독립 구현, mpmath)

- s1_closed.py: 자료 (u, t, m, beta, b_0, h, lambda) 를 (1.2), (1.3), (A-data) 로 계산. c(h, lambda) = 0 (잔차 1e-61), H_g 식, (par-F2), hat t = t(1+e). L1 을 [E] 의 정의 (값, 반지름 미분, 접선 미분의 6x6 공분산, exponents.tex:5 의 K) 로 계산해 (par-closed) 와 대조: a=4,6,8, b=41~10241 홀수, 21 자료점, 294점, 최대 상대 차 3.4e-31. L1(0) = 0, L1'(0) = 0 도 확인.
- s2_scan.py: a=4,6, rho=0.2,0.5,0.8, b=161,641,2561,10241,40961, 자료점 54개. sigma 를 K=1e-5~1e6 로그 격자와 x 격자로 훑음 (6336 평가, 160자리). 양수 0건. lem:par-out, lem:par-in, (par-const) 위반 0건. 띠 안 최댓값을 황금분할로 다듬고 정의로 재평가 (상대 차 3e-17 이하).
  b^2 * max: a=4 는 -1.7510 (b=40961), a=6 은 -12.4429 (b=40961). 극한 -(1-w)/4 ((1-u_a)/u_a)^2 는 a=4: -1.75131, a=6: -12.44662, a=8: -38.52463. 원고의 -1.751, -12.44, -38.5 와 맞음. b=641, rho=0.2, R=5.7 에서 -2.27 (극한과 30% 차, 원고 :392 (iv) 와 일치). 큰 R 에서 max L1 = M(hat t) 가 5자리까지 일치하고 최대점의 K 도 K_+(hat t) 와 일치.
- s3_model.py: lem:par-model, lem:par-elem 무작위 검사. rem:c1-parity 의 수 (a=4, rho=0.6, eps sqrt b = 0.45): -4.261e-6, -2.663e-7, -1.669e-8, -1.044e-9 재현. c(4, E_0) = 2.537e-7, E_0(4) = 1.79409, u_th(4) = 1.81544 재현.
- [미확인] rem:par-status(3) 의 스크립트 이름, 187점/229점/133,063 평가, 1e-25 는 그 폴더를 보지 않아 대조하지 못했다. a=8 의 띠 훑기는 내가 하지 않았다 (닫힌 꼴 대조와 극한 상수만).

## 3. 넓힌 진술의 일관성

홀짝 가정의 맞물림 [확인]:
- abstract.tex:2 "a and b are not both odd". intro.tex:37 thm:main 같은 가정 + 괄호 풀이.
- assembly.tex:73 Step 5: b 짝수는 prop:c1 (c1.tex:223, "a 홀 b 짝, 또는 둘 다 짝"), a 짝 b 홀은 prop:par-c1 (parity.tex:354, a >= 4 짝수, b 홀수). a 홀 b 홀은 어디에도 없음. 빈 경우 없음, 겹침 없음.
- assembly.tex:54-59: eps^{(1')}, b^{(1')} 가 eps_o 와 b_* 에 들어감. a 홀수면 1/2, 0.
- assembly.tex:79 Step 8 의 가정 목록은 criterion.tex:20 과 같음.

b 홀수에서 다른 조건의 증명 [확인]:
- 구조 논거. (C0), (C2), (C3) 에 나오는 겹침은 전부 양수다. (C2): z.tau = p, tau.tau' = q in (2p-1, 1), prop:c2 는 1-p <= eps_2 <= 1/2 (c2.tex:757-759) 이므로 q > 0. (C3): k in [k_1, k_2], k_1 = p - kappa_a eps > 0 (c3.tex:683, assembly.tex:77). (C0): 한 쌍, 겹침 p. 양수 q 에서 xi, xi', xi'' 는 q^b = exp(b log q) 로 b 의 실해석 함수이고, 정의 (K) 는 이것들만 쓰므로 홀짝이 들어올 자리가 없다.
- grep: data.tex, c2.tex, c3.tex 에 parity, odd, even, antipod, q -> -q 대칭, q<0 의 사용 없음. 걸린 것은 c2.tex:345 (좌표 반사 iota 에 대한 홀함수, 차수와 무관), c3.tex:380 (|k|^{b-2}, k>0 에서의 절댓값 표기), data.tex:536 (안쪽 쌍 sigma^2 = p - |q|, 부호 무관한 한계), data.tex:539 (chi^2 = (k^2/p)^b, 제곱으로 정의). p^{b/2} 는 양수 p 의 실수 거듭제곱.
- lem:reduction 은 (C1)~(C3) 증명에서 직접 쓰이지 않음 (c2.tex:537 "Compare", c3.tex:301 "We prove it directly").
- [E] Prop 3.2, 3.3 (formula.tex:18-28, 77-81): 증명에 홀짝 없음. L1(0) = L1'(0) = 0 은 차수 >= 3 만 사용.
- 수치 점검 s4_c2c3_parity.py: L2(c) (12x12 삼중점 정의) 와 쌍 지수 T(E,y,k,h,l,0) - T 를 b = 짝, 홀, 짝 연속 세 값에서 같은 eps 로 계산. 홀수 값은 두 짝수 값의 평균과 1e-6 ~ 1e-13 차 (한 걸음 변화의 1/100 ~ 1/1000 이하), 즉 b 에 매끄럽고 홀짝 교대 없음. 세 모형 (4,0.5,640~642), (3,0.5,2560~2562), (6,0.3,1280~1282). L2(0) = 0, T(pair at k=p) = T 도 세 b 모두에서 1e-38.
- (C1) 만 음의 겹침을 쓴다. 거기서 홀짝이 쓰이는 곳은 lem:c1-ends(c) (둘 다 짝) 와 parity.tex 뿐이고 Step 5 가 이를 정확히 적고 있다.

## 4. [E] 의 기준과의 대조

- (C1) 의 원문: criterion.tex:9 "L1(q) <= 0 for |q| < p". L1 의 정의: exponents.tex:43. 원고 c1.tex:11-14 의 (c1-L1) 은 exponents.tex:5 의 K 에서 2c(h, lambda) 를 뺀 것 [확인, 수치로도].
- 가정: criterion.tex:20 "3 <= a < b, not both odd", :2 의 m < 1/sqrt B, t < 1/sqrt v, b_0 > 0. 원고 Step 3, Step 8 과 같음.
- (C1) 이 쓰이는 곳: criterion.tex:66 한 번 (E(#A)^2 <= e^{3 eps N}). 여유 불필요. rem:par-crit(1) 의 서술과 같음.
- 홀짝이 다른 경우의 q -> -p 처리: criterion.tex:66 의 한 문장. rem:par-crit(2) 의 인용은 정확. xi'(p)^2 - xi'(-p)^2 = 4 A_p rho p^{b-1} [확인]. (par-closed) 의 1, 3, 4항이 -inf, 2항 유계 [확인].
- rem:par-crit(3) 의 유보는 타당하다. 내 판단 [추정]: z' -> -z 에서 여섯 범함수의 공분산 S 는 퇴화하지만 (f_a(z') -> f_a(z), g(z') -> -g(z)), 접선 기울기 둘 (d_t f_a + d_t g, -d_t f_a + d_t g) 의 공분산은 퇴화하지 않고, 값과 반지름 미분은 delta 창에서 적분되므로 밀도의 기여는 N 에 무관한 다항 크기 이하이다. 따라서 [E] 의 한 문장은 채울 수 있어 보인다. 다만 [E] 에 쓰여 있지 않다는 원고의 서술이 정확하다.
- check/identities.py 의 여섯 혼합 (4,40), (3,20), (3,100), (4,60), (3,30), (4,100) 은 모두 b 짝수 [확인]. :384 의 서술과 일치.

## 5. 공개 전 필수 수정

1. parity.tex:380 마지막 문장 "For fixed b the band lies at a positive distance from q=-p." 는 거짓이다. 띠는 :181 에서 {sigma <= K_0 p^{b-a}} 로 정의되어 q = -p 까지 닿는다. 참인 것은 "띠 안의 최댓값이 q = -p 에서 양의 거리에 있는 점에서 얻어지고 q -> -p 에서 L1 -> -inf" 이다. 이 문장은 [E] 의 "근방 제외" 논법과 이어지는 자리라서 독자가 "띠 전체가 제외 근방 밖" 으로 읽을 수 있다. 증명에는 쓰이지 않는다 ((C1) 은 |q| < p 전체에서 증명됨). 고치는 안: 문장을 지우거나 "For fixed b the neighbourhood of q=-p that is excluded there can be taken as small as one likes, and (C1) is proved here on all of |q|<p." 로 바꾼다.

그 밖에 틀린 식, 구멍, 누락된 가정은 찾지 못했다.

## 6. 권장

1. assembly.tex:61 Step 1 의 "In particular 1-p <= min(eps^{(1)}, eps^{(3)}, eps_2) ... Propositions c1, c2, c3 apply" 에 eps^{(1')} 과 Proposition par-c1 이 빠져 있다. 바로 앞 문장 (eps_delta <= eps_o) 으로 논리는 닫히지만 이 문장에도 넣는 것이 맞다.
2. parity.tex:108 "W >= W_a > 0 by Lemma c1-pure": W_g >= 0 은 뒤의 lem:par-elem(b) 에서야 나온다. "W_g >= 0 (조건부 분산)" 한 마디를 여기에 넣는다.
3. 기호 충돌: parity.tex:343 의 \epsilon_4 는 data 절의 \varepsilon_4 (= eps_*) 와, C_4 는 c2.tex:534 의 C_4 와 겹친다. 또 e 가 세 뜻 (:225 의 오차 e, :271 의 인자 e, :15 의 frak e) 으로 쓰인다. 이름을 바꾸는 편이 낫다.
4. :392 (iv) 와 intro.tex:94 의 "-12.44": 극한값은 -12.4466 이라 반올림하면 -12.45 이다. -12.44 는 b=40961 의 값 (-12.4429). "극한 -12.447, b=40961 에서 -12.443" 처럼 구분해 쓴다.
5. assembly.tex 의 수치 절 (ssec:Z-num) 의 표와 조사는 b 가 전부 짝수다 (2560, 40960, 655360, 10^7). "(C0), (C2), (C3) 은 양의 겹침만 써서 홀짝이 들어오지 않는다" 는 한 문장과 홀수 b 점검 한 줄을 넣으면 Step 5 의 "The parity of the degrees is not used in the other steps" 가 뒷받침된다 (s4 가 그 점검).
6. intro.tex:94 "the gradient at -z has tangential part 2 nabla g(z)" 는 "2 nabla_T g(z)" (접선 성분) 로. c1.tex:244 는 이미 그렇게 쓰고 있다.
7. b_* 에 b^{(1')} (매우 큼) 이 a 짝수이면 b 짝수에도 들어간다 (assembly.tex:57). 틀리지 않으나 짝수 b 의 문턱을 불필요하게 키운다. b 의 홀짝별로 문턱을 나누거나 한 줄로 밝힌다.
8. "one round of independent checking only" (abstract, intro.tex:47, :68, :94, assembly.tex:73, :129, parity.tex:4, :390): 이번 심사를 셈에 넣을지 정해 횟수를 맞춘다.
9. NOTATION.md 의 라벨 표에 sec:par, prop:par-c1 이 없다 (내부 문서).

## 만든 파일 (전부 이 폴더)

- REPORT.md (이 문서)
- lib9.py (자료, [E] 정의의 L1, 닫힌 꼴, Upsilon)
- s1_closed.py, s1_out.txt (닫힌 꼴 대 정의)
- s2_scan.py, s2_out.txt (띠 훑기, 보조정리 부등식, b^2 max)
- s3_model.py, s3_out.txt (모형 함수, 기초 부등식, 인용된 수)
- s4_c2c3_parity.py, s4_out.txt ((C2), (C3) 의 홀짝 무관 점검)

실행 시간: 각 스크립트 1분 이내 (s2 가 25초로 가장 김).
