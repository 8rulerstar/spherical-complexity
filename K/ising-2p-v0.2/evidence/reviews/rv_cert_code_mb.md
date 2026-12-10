# 인증 코드 독립 검토 (맥북, 2026-12-09)

대상: certify-even/calc/cert_low.py (PROOF.md 11절 보충), odd-p-trunc/calc/ia.py, cert.py, cont/{m3,cf3_helpers,tm2,ct3,cn3,cf3}.py
(CERT-CONT.md, REPORT2.md 3절). 공용 기반 certify-even/calc/iv.py, jet.py, model.py 는 이 대상들이 의존하는 범위만 다시 읽었다.
방법: 정적 읽기 + scratchpad 사본에서 소규모 재현·변이 시험 (단일 프로세스, BLAS 1스레드). 원본 파일은 수정하지 않았다.
표시: 필수 = 문서의 [인증] 주장이 지금 문구 그대로는 성립하지 않거나 근거가 빠진 것, 권장 = 고치면 좋은 것, 참고 = 기록.

## 결론

- cert_low.py, ct3.py+tm2.py, cn3.py, cf3.py 의 바깥 반올림·덮개·나머지 항 처리에서 결과를 뒤집는 오류는 찾지 못했다.
- 필수 1건: cert.py 가 c 를 float(0.9) 로 바꿔 쓴다 (REPORT2 3절의 격자점 [인증] 이 c=9/10 이 아니라 c=float(0.9) 에 대한 것).
  CERT-CONT 의 연속 덮개(ct3)는 이 함수를 쓰지 않아 영향 없음.
- 권장: 구간 끝 소수 리터럴의 float 반올림 방향(아래 끝이 실제보다 큼), RMAX/KMAX 의 η 조건 주석, 표의 "최소 하계" 가 누적값인 점 등.

## 필수

1. **cert.py 의 c 가 정확한 9/10 이 아님.** `cert.py:17` `Fr(x)=F(float(x))`, `cert.py:63` `c=Fr(c)`, `cert.py:144` `c_=Fr(c)`.
   main 이 `c=float(sys.argv[1])` (cert.py:169) 를 넘기므로 Psi_up 과 Sigma_low 가 c = 0.90000000000000002220... 로 계산한다.
   REPORT2 3.3 의 "384점 전부 OK [인증]" 은 엄밀히는 (c,p)=(float(0.9),3) 에 대한 것. 여유(≥5e-9)에 비해 차이(2.2e-17)는 무시할 만하나
   [인증] 표시의 대상 모형이 다르다. 고칠 것: `c=F(9,10)` (또는 `F(sys.argv[1])` 처럼 문자열에서 Fraction) 로 바꾸고 재실행하거나,
   REPORT2 3.3 에 "c=float(0.9)" 를 명시. 이 격자점 결과가 유일한 인증 근거인 곳은 e∈(e_9,E_t) 의 격자점(e=0.6813, 0.68133, E_t)뿐이다.
   (q, e 를 float 로 쓰는 것은 점별 주장이라 문제 없음.)

## 권장

1. **구간 아래 끝 소수 리터럴의 반올림 방향.** Fraction 으로 확인한 값:
   float('0.20919365') − 0.20919365 = +8.8e-18, float('0.68') − 0.68 = +4.9e-17.
   cert_low.py:148 과 ct3.py:198, cf3.py:20 은 argv 를 float 로 읽어 [float(E_LO), ...] 를 덮는다. 따라서
   PROOF.md 11절·HANDOFF 30절의 "e∈[0.20919365, E_t]" 는 [0.20919365, float(0.20919365)) 를, CERT-CONT 0절의 "e∈[0.6800, e_9]" 는
   [0.68, float(0.68)) 를 덮지 않는다 (CERT-CONT 의 원점 근방 cn3 은 e≥0.6795 라 괜찮고, 빠지는 것은 TH/FP/FN 영역).
   폭은 1e-17 수준이라 실질 영향은 없지만 주장 문구를 float 값으로 쓰거나 (예: "e ≥ 0.2091936500000000088"), 아래 끝을 한 ulp 내려 다시 돌릴 것.
   위 끝(0.2095, 0.6813137317601978 등)은 이웃 실행과 같은 float 이고 0.6813137 의 float 는 소수보다 커서 문제 없음.
2. **RMAX=KMAX=4.5 의 η 조건.** cert.py:16,120 주석은 "ρ ≤ L+2+η, η≤1/4". REPORT2 1절은 L=2+2η 라 L+2+η=4+3η ≤ 4.5 는 η≤1/6 일 때만이다
   (REPORT.md:28 처럼 Ω_η={λ_max≤2+η}, L=2+η 이면 4+2η ≤ 4.5 ⇔ η≤1/4). L 의 정의를 한 곳으로 맞추고 η 상한을 문서에 적을 것.
   또 joint.py:92 의 a 는 float 정규화라 |a|²=1±1e-16; k_a ≤ (L+2+η)|a|² 에서 η 여유로 흡수되므로 문제 없으나 한 줄 언급 권장.
3. **CERT-CONT 2절 표의 "최소 하계" 열은 누적 최솟값.** ct3.py:225 의 `worst` 는 띠마다 초기화되지 않는다(ct3.py:204). 표는 띠 6 에만 "누적 최소"
   라 적었지만 띠 1-8 의 값 모두 누적이다(예: 띠 3 의 1.109e-7 은 띠 1 의 값). 결론에는 영향 없음. cf3.py 의 min_lb 도 같은 구조(cert_far 사본).
4. **ct3.py 머리 주석이 실제 구현과 다름.** ct3.py:6-7 은 "2-variable order-2 interval jets ... M(c)+grad M(c).d+..." 라 하지만 실제 평가는
   tm2.TM2 의 중심 전개 테일러 모형 `M.range()` (ct3.py:187-190). CERT-CONT 2절 설명은 맞다. 주석만 고칠 것.
5. **cn3.py 마지막 τ-상자의 A2=0.** cn3.py:65 는 τ_t 를 포함하는 마지막 상자 [ed[-2], TT_HI] 에서 A2=0 을 쓴다. TT_HI 에서는 D>0 (로그: D(hi)≥1.6e-14)
   이므로 이 상자의 인증은 τ≤τ_t (e≤E_t) 부분에만 유효하다. 문서 주장은 e≤E_t 라 맞지만, cn3_qA_fine.npy 의 마지막 행 qA 를 e>E_t 에 쓰면 안 된다는 점을
   CERT-CONT 1절에 한 줄 적을 것 (ct3 의 띠 10 위 끝 0.6813437317601978 이 E_t 보다 큰지 미확인).
6. **cn3 의 a0=2Σ, a1=0 과 U''(0)=κD (p=3) 의존.** cn3.py:5,65 는 a1=0 과 A2=κD/2 를 해석적으로 쓴다. p=3 에서는 Γ'(0) 에 Cov(Δ,Δ')' 항이 추가되지만
   y_Δ'=0 이라 γ, F_qt 에 들어가지 않음을 확인했다(CE PROOF 3절 식에서). 다만 a1=0 은 CERT-CONT 1절에서 [증명 개요] 이므로, 이 덮개 전체가 그 개요에
   기대고 있다는 것을 0절 전제 목록에 명시할 것 (지금은 "Ψ''(0)=κD 와 경로 1차 도함수" 만 적혀 있음).

## 참고 (확인한 것, 문제 없음)

### (1) 바깥 반올림
- iv.py: +,−,×,÷,√ 뒤 nextafter 한 칸 (iv.py:18-47). exp/log/atan/Φ/Owen T/Φ₂ 의 나머지 항 공식 확인 (exp 19차 항 1.5|r|^19/19!, log 2z^{2N+3}/((2N+3)(1−z²)) 와
  |z|≤3−2√2<0.1716, Φ 의 비 ≤64/323, Owen T 교대 꼬리, |a|>1 항등식은 h 부호와 무관한 형태라 지시함수 불필요). NaN 은 판정에서 모두 실패로 전파
  (np.minimum/maximum 이 NaN 전파, 판정은 `lb>0`). 나머지 항의 `**` (libm pow) 는 1.0000001 배 또는 큰 여유로 덮임 (PROOF 8절 기재와 같음).
- ia.py: Fraction 정확 연산 후 2^-170 격자 바깥 반올림 (ia.py:7-15), exp 나머지 2|t|, atanh 꼬리, isqrt 검사, Machin 교대 꼬리, Φ 비≤1/2 꼬리,
  Φ₂ tetrachoric 꼬리 K²|r|^{N+1}/((N+1)(1−|r|)) 는 φ(h)φ(k)·(Cramér 상계) 보다 크다 (1/(2π)·e^{−(h²+k²)/4} ≤ 1 을 버림). 모두 맞음.
- cert_low.py: 계수는 Fraction 다항식 → iv.const (cert_low.py:80), c=F(9,10) 정확 (cert_low.py:51). float 계산은 시행점(cert_low.py:154-192)과
  분할 판단(aq, ae)에만 쓰인다. d1=dn(2δ) 는 덮개 쪽으로 보수적 (cert_low.py:226).
- ct3.py: C=const('0.9') (m3 → model.C), 상자 반폭 hq, he 는 float 차를 nextafter 로 올림 (ct3.py:186) 이라 실제 상자를 덮는다.
  ε 은 eps_cert(정확 유리수) + 계수 반올림 차 |δc0|+|δβ|·RMAX·KMAX+|δγ|·KMAX 를 float 로 올림 (ct3.py:162-168); ℓ_u 와 ℓ_e 의 전개가 같은 식임을 대수로 확인.
- eps_cert (cert.py:121-139): Q(d) 는 gp≥0 (joint.fp=u²/(2(1+u))≥0) 이라 d 에 비감소, k 에 대한 최대는 오목 이차의 절단 최대. 분지한정의 가지치기는
  `out=max(out,ub)` 로 상계를 유지. flow_poly 는 f(u)=½(log(1+u)−u+u²/2) (joint.py:17) 의 교대급수를 음의 항(j=8)에서 끊은 하계. 맞음.
- cert.py Sigma_low: J(u)=max_m min_λ L(λ;m) (annealed core.py:26-33) 이므로 고정 m 의 min_λ 하계는 J 의 하계. 볼록 L 의 괄호 하계 L(la)+L'(la)(lb−la) 맞음.

### (2) 상자 덮개
- cert_low: e 띠는 linspace/기하 끝점이 공유 float, q 는 [QA, 1−d1] 를 edges 로 빈틈없이, 반분은 같은 중점 공유. q∈[1−d1,1) 은 7절 끝점.
  q 아래 끝 1.0−0.29 는 정확하지 않지만 (Fraction 차 −5.6e-17) cert_near 가 q≤0.3 을 덮어 겹침. 위 끝 0.2095 는 cert_far_low 의 아래 끝과 같은 float.
- ct3: q 칸은 Q_LO 부터 기하로 Q_HI 까지 연속, Q_LO 는 띠와 겹치는 cn3 τ-상자 q_A(+) 의 최솟값 (ct3.py:207-209). cn3 τ-상자는 연속이고 e(τ) 연속이라
  hit 상자 합집합이 띠를 덮는다. 실패 상자는 fails 에 남고 로그는 모두 fails_total=0.
- cf3: SIGN<0 에서 q 상자를 [−qh,−ql] 로 뒤집음 (cf3.py:46-47), 끝점 bound 는 H((1−|q|)/2) 대칭. q<0 은 cn3 (−0.3,0) 과 0.29 에서 겹침, q>0 은 ct3 0.125 와 FP 0.12 겹침.

### (3) 문서 수치와 로그
- PROOF 11절: logs/cert_low.log DONE 줄 "16 strips, 10057 boxes, 2.858e-05, 354s", FAIL 없음. 일치.
  사본 재현: 띠 15 (e∈[0.209346825, 0.2095]) 를 같은 인자로 돌려 boxes=411, min_lb=5.807e-03 이 로그와 같은 값.
- CERT-CONT: TH 띠 0-8 상자 65+59+48=172, 75, 166, 264, 277, 439, 725, ε 최대 4.01e-10, FN 765/2.311e-3, FP 1059/5.270e-7, q1 0.94400933~0.94459166. 일치.
  TH 로그에는 DONE 줄이 없음 (띠 9 중단, 문서 기재와 같음).
- REPORT2 3.3: C 의 CERT 줄 8개 모두 48/48, 최악 여유 −6.3478e-08 (e=0.68) … −4.9930e-09 (E_t), −5.3399e-09 (e=0.68133). 일치.
- "최소 하계" 는 통과한 상자 하계의 최솟값이라 실제 여유가 아니라 분할 깊이에 따른 값 (예: cert_far_low 1.363e-6 < cert_low 5.8e-3, 같은 e 근방). 해석 주의.
- logs 에 문서에 없는 새 로그(cont_trunc_hump_s0_mb_repro, s9_mb_qlo, s9s10_mb_qhi, s10_mb_qlo) 가 있음. 다른 에이전트의 진행분으로 보이며 이 검토는 평가하지 않음.

### (4) 테일러 모형 나머지
- tm2.py: 곱의 나머지 f.R·g.prange+g.R·f.prange+f.R·g.R 와 3·4차 단항의 상자 범위 (tm2.py:46-51), 합성의 3차 Lagrange 항 g'''(range f)/6·(range t)³ (tm2.py:57-62),
  Φ₂ 의 3변수 2차 전개 + 3차 항 (jet.py 3차 계수 범위, tm2.py:77-99). 불변식 "R∋0" 이 모든 연산에서 유지되어 전개점 a0 가 range f 안에 있으므로
  Lagrange 중간점이 범위 안에 든다. 맞음. TM2.var 의 셋째 인자 h 는 쓰이지 않음 (tm2.py:18, 무해).
- jet.py: compose 는 점별 Faà di Bruno (상수항 0 인 t 와 f^{(j)}(범위)/j!), integrate 의 c_t = D_i.c_{t−e_i}/t_i, 각 함수의 도함수 계수
  (recip, exp, log, sqrt 이항계수, Φ 의 He_{j−1}) 확인. cert_low/cert_far 의 2차 Lagrange 형식에서 c[3..5] = (2,0),(1,1),(0,2) 순서 (jet.py:14) 확인.
- cn3: f = A2 + X·(a3+…+a8X^5+RX^6) 의 Horner (cn3.py:70-72), 둘째 판정형 (A2≤0, 꼬리<0 ⇒ s>0 에서 f<0) 맞음. a2a 는 κ_lo·D_hi/2 (D_hi≤0) 로 κD/2 의 상계.

### (5) 수식 대조
- cert_low: C = Γ_tt − Γ_tSΓ_St/V_S − Γ_tDΓ_Dt/V_D 가 model.py:57 의 Γ_te Γ_ee^{-1} Γ_et 와 같은 식 (V_S=(½+ξ)/2, V_D=(½−ξ)/2, S·D 무상관),
  m_c/w = Γ_tS/(V_S w), 상수 −e²/(½+ξ), 1−|r|=(A−ξ')/A, quad 와 Φ₂ 도함수의 (h−sk)²+2s(1−|r|)hk 꼴이 원식과 항등. W, Qp, XI, XI1 이 d=1−q 정의와 맞음.
- ct3 UB 와 cert.py Psi_up: G=LKLᵀ 의 L 행, θ, k0, c2=τ/Dn, c1=−γ/Dn, cc0=γ²s2/(2Dn) (cert.py 의 1/(4A s2²)−1/(2s2) 등과 대수적으로 같음), C_{y,β}, bconst, h,k 가 일치.
- m3.py 는 model 의 P, A, BB, S0 를 다시 설정. model.py 에서 P 의존 상수는 이 넷뿐이고 함수들은 호출 시 전역 P 를 읽음. 맞음.

## 변이 시험 (scratchpad 사본, <scratchpad>/review_cert/)
실행: python3 (numpy 2.1.3), OMP_NUM_THREADS=1, 단일 프로세스. m3.py 사본의 경로 R 만 사본 위치로 바꿈.
- cert_low 재현: `cert_low.py 0.20934682500000001 0.2095 1 0.29` → boxes=411, min_lb=5.807e-03 (logs/cert_low.log 띠 15 와 같음, 2초).
- cert_low 변이: UB 에 상수를 더한 사본 `cert_low_mut.py` (MUT 환경변수, cert_low_mut.py:140).
  MUT=0.006 → `FAIL d=[5.4168e-05,5.4189e-05] ... lb=-1.845e-04` (MAXIT=15) 로 잡힘. 즉 판정이 끝점 쪽 d≈d1 에서 실제 여유(약 6e-3) 를 따라간다.
  MUT=0.05 → 200초 안에 MAXIT 에 닿지 않아 결과 줄 없이 시간 초과 (거짓 통과 없음).
- ia.py: exp(1), Φ(−3.3, 0, 2.2), Φ₂ 3점 ((0.3,−1.2,0.45), (−2.5,1,−0.5), (0,0.1,0)) 이 scipy 값을 포함 (폭 1e-49~1e-50).
  tetrachoric 꼬리를 K=0 으로 지운 변이는 폭만 1.14e-50 → 1.00e-50 으로 줄어, 이 점들에서는 꼬리 항이 결과를 좌우하지 않음 (꼬리 공식은 정적 검토로 확인).
  |h| 가 큰 점 (−6,−5.5,0.49), (4,3.5,0.2) 은 정확 유리수 합이 느려 280초 안에 끝나지 않음 (정확성 문제는 아님, 참고).
- cert.Fr(0.9) == F(9,10) → False, 차 +2.22e-17 (필수 1 의 근거).
- eps_cert 변이(교대급수를 양의 항에서 끊은 비하계)는 시간 제한으로 실행하지 못함. 정적 검토만.

## 남긴 것
- 원본 저장소에서 새로 만든 파일은 이 문서 하나. 사본과 시험 스크립트는 scratchpad (review_cert/r/..., review_cert/t_ia.py), 백그라운드 프로세스 없음.
