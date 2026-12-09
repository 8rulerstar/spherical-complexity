# 독립 검토: explicit-c (정리 X, p=4, c∈[9/16,1)) 코드와 논증 (2026-12-09)

대상: `explicit-c/EXPLICIT-C.md`, `explicit-c/calc/{modelc,taurange,certnear_c,certfar_c,iv,jet,tm}.py`.
줄 번호는 검토 시점(17:41) 파일 기준. 돌고 있는 far 프로세스와 로그는 읽기만 했다(head, grep).
확인 계산 스크립트: `rv_explicit_c_calc/chk1.py`, `chk2.py` (원래 작업 폴더에서 이 패키지로 옮김) (부하 확인 후 1개씩, BLAS 1스레드).

## 필수

1. **far 가 끝나지 않았는데 정리 X 와 표가 [인증] 으로 적혀 있다.** EXPLICIT-C.md:101 은 `FAR_TABLE` 자리표시자이고,
   검토 시점 로그는 far_low 만 `# DONE` (far_a3 4개, far_c1·c2 2개, far_b1 2개, far_b2 1개 c-상자 완료, far_a4 0개).
   그런데 EXPLICIT-C.md:11(정리 X 머리), :22(QA≤q≤q1 행), :23(q1 행), :25(Σ>0 행), :26(c=1 행, far_b2), :40(P1), :42(P3) 가 [인증] 이다.
   고칠 것: far 완료 전에는 해당 행을 "진행 중" 으로 두고, 완료 뒤 4.2 표를 채울 때 c 합집합을 기계적으로 확인한다.
   far 로그는 중단·분할 실행이 섞여 있어 (far_a.log 는 cbox 0 만 유효, far_a3 는 87/128 에서 끊음, far_b2 는 31/32 에서 끊고 [31/32,1] 은 새 실행, EXPLICIT-C.md:130-137)
   "완료된 `cbox` 줄만 모아 Fraction 으로 [9/16,1] 을 빈틈없이 덮는지, 각 줄의 헤더 QA (c<19/32 는 11/64, c≥19/32 는 9/32) 와 E1=1/2 가 맞는지"
   를 확인하는 작은 스크립트를 두고 그 출력을 로그로 남기는 것을 권한다. near 쪽은 근거가 있다 (near_low2/near_a/near_b 의 c-상자 4+24+28 개, 폭 1/128, 모두 DONE).

2. **E_t(c) > 1/2 가 인증 사슬에 없다.** 정리 X 1 (EXPLICIT-C.md:12) 은 D_c 의 영점이 [1/2, √log2] 안에 정확히 하나라고 하고, 2 는 [1/2, E_t) 를 다룬다.
   그러나 코드가 확인하는 것은 D(τ_L;c)<0 (taurange.py:17) 과 e(τ_L;c)≤1/2 뿐이라, τ_t(c) 가 (τ_L, τ(1/2)) 에 있어 E_t(c)<1/2 인 경우를 배제하지 못한다
   (그 경우 1 의 진술이 틀리고 2 는 공허해진다). 근의 존재는 D(τ_H)>0, D(τ_L)<0 에서 오지만 위치 하한이 없다.
   내 확인 (chk2.py, 저장소의 iv/modelc 로 구간 계산): c-상자 [9/16+i/128, 9/16+(i+1)/128], i=0..55 마다 e(τ;c).lo ≥ 1/2 인 점 τ 에서 D(τ;c).hi < 0 (최댓값 -0.4467).
   D 의 τ-증가 (near 의 mono_check) 와 합치면 E_t(c) > 1/2 이므로 결론은 성립한다. 고칠 것: 이 판정을 taurange 또는 certnear_c 에 assert 로 넣거나,
   이 검토의 계산을 근거로 1절 (EXPLICIT-C.md:38-39) 에 한 줄 추가.

## 권장

1. **정리 X 3 의 Σ>0 근거.** EXPLICIT-C.md:43 은 e∈(E_t, e_+) 에서 "Σ>0" 라고만 쓴다. Σ(E_t)>0 (far Smin) 과 Σ_c 의 순오목 (A:105-106) 에서
   (E_t, e_+) 위 Σ>0 이 나온다는 것을 인용과 함께 적는다. e_+ < √log2 < 853/1024 이므로 그 구간의 D>0 은 인증 범위 안이다 (:39, 맞음).
2. **far 제외 규칙이 near 의 단조성 인증에 의존한다.** certfar_c.py:148-151 의 제외는 EHC ≥ E_t(c) 를 쓰고, 이것은 D 의 τ-증가에서 온다 (taurange.py:5).
   D'>0 은 certnear_c.py:106 의 mono_check 에서만 인증되므로 far 결과는 near 실행에 의존한다. 2절 (EXPLICIT-C.md:59-60) 에 이 의존을 명시한다.
   (논리 자체는 맞다: far 하위 상자의 tHs 가 near 의 tTop 보다 커도 τ_t(c) < near 의 τ_H ≤ tTop 이므로 E_t ≤ e(tHs) 가 성립.)
3. **certnear_c.py:92 `A2/xh**2` 의 반올림.** EXPLICIT-C.md:87 은 "여유가 커서 영향 없다고 봄, 추정" 이다. 증명으로 바꿀 수 있다:
   계산값 v' = v(1+δ), |δ| ≤ 2.3·2⁻⁵³. v ≤ 0 이고 v'+s.hi ≤ w < 0 일 때, |v| ≤ 2|s.hi| 이면 오차 ≤ 4.6·2⁻⁵³|s.hi| 이고, |v| > 2|s.hi| 이면 v+s ≤ v/2 < 0.
   따라서 |s.hi| < |w|·2⁵³/5 (worst/q⁴ 최소 여유 1.8e-8 기준 약 3e7) 이면 충분하다. 또는 `IV(A2)/IV(xh).sqr()` 의 hi 로 바꾸면 논증이 필요 없다.
4. **안 쓰는 함수.** certnear_c.py:30-45 `find_tau`, certfar_c.py:51-63 `find_tau` 는 호출되지 않는다 (둘 다 taurange.tau_range 사용).
   후자는 6절의 "c-상자 전체 구간으로 τ_H" (E_H 가 0.02 커진 판) 그대로라 읽는 사람이 혼동할 수 있다. 지우거나 "미사용" 주석.
5. **2절 표현.** EXPLICIT-C.md:55 "D≤0 인 (c,τ) 는 모두 [τ_L,τ_H] 안에" 는 e<1/2 인 D≤0 점 (τ<τ_L) 도 있으므로 "e≥1/2 이고 D≤0 인" 으로.
6. **`anal` 의 κ 부호.** certnear_c.py:87 의 κ_lo·Db/2 는 κ_lo ≥ 0 이면 κD ≤ κ_lo D ≤ κ_lo Db, κ_lo < 0 이면 κD ≤ 0 ≤ κ_lo Db 로 어느 쪽이든 상계다.
   후자는 κ ≥ 0 (ȳ>-1 에서) 이 필요하므로 2절 (EXPLICIT-C.md:50) 에 "κ>0 사용" 을 적는다.

## 참고 (확인한 것)

- **사본 일치.** iv.py, jet.py, tm.py 는 ../certify-even/calc 와 `diff` 동일. modelc.py 와 model.py 의 차이는 문서 3절 설명과 일치 (set_c, xis 재작성, kq, sigma_lower_chord).
- **바깥 반올림 (a).** 사칙·√ 는 연산 뒤 nextafter 1칸 (iv.py:18-47, 75-78), 0 포함 나눗셈과 음수 √·log 는 NaN 으로 판정 실패.
  초월함수 나머지 항 대조: exp 18차 + |r|¹⁹/19!·1.5 (iv.py:100-106), log 2·atanh 13항 + 2z²⁹/(29(1-z²)) (iv.py:119-125, |z|≤0.1716 맞음),
  atan 반각 2회 + x³¹/31 (iv.py:132-139), Φ 160항 + 기하 꼬리 ρ=64/323 (iv.py:149-155), Owen T 교대급수 다음 항 (iv.py:173-181). 식과 차수 일치.
  나머지 항 안의 float pow 와 Jet/TM compose 의 자연 확장은 RV 와 CE 8절 (CE:141-149) 이 이미 다룬 그대로.
- **리터럴.** 새 코드의 판정에 들어가는 상수는 모두 2진 유리수 (2.0, 5.0, 0.5, float(P)=4, 8, E_TOP=853/1024, QN, QA, E1, c 격자; dy() 와 격자 assert,
  certnear_c.py:21-24, 98; certfar_c.py:17-19, 108). ESTRIP, QREL, 0.01, TW 는 분할에만 쓰여 정확할 필요 없음. CRAMER_K=1.0865 ≥ 1.086435 (tm.py:8).
  modelc 의 식 대조: ξ=(cq²+(1-c)q⁴)/2, ξ'=cq+2(1-c)q³, A=2-c, B=6-5c (modelc.py:19, 26-30) 맞음.
- **jet 색인과 테일러 형식.** certfar_c.py:24-26 의 I1, I2 와 :105 의 POS2 는 맞는 다중지수. 중심 점 jet (c[0]=값, c[1]=기울기) + 상자 jet 의 2차 계수
  (∂^αf(ξ)/α!) 로 f(x0)+∇f·d+Σ_{|α|=2} 의 라그랑주 형식 (certfar_c.py:86-94) 이 맞다. 혼합항은 한 번만 더함.
- **현 하계의 범위 확인.** modelc.py:101-102 의 `u.c[0]` 은 jet 의 상자 전체 치역 (jet.py:4) 이라 상자 전체에서 u∈[ua,ub] 를 확인한다. u(τ)=τ+s(τ)>0 이므로 r>0.
- **cut/skip (b).** skip 은 D(τ_lo).lo>0 (상자 전체 D>0, 대상 점 없음), cut 은 D≤0 점에서만 A2=min(a2c,0) 이 상계. D 의 τ-증가는 같은 c-상자의 mono_check 가
  [τ_L, tTop] ⊇ [τ_L, τ_H] 에서 인증. 넓이 합은 이분 트리 + Fraction 으로 덮개 확인 (certnear_c.py:126-127). far 의 제외 상자는 모든 점에서 e>E_t(c) 라 (P) 대상이 아니다.
- **τ 범위 (c).** τ_L=min τ_L,s 와 e 의 τ-증가로 e(τ_L;c) ≤ 1/2, D(τ_H,s;c)>0 과 D 증가로 τ_t(c)<τ_H, E_t(c) ≤ e(τ_H,s;c) ≤ E_H. 논리 맞음.
  linspace 소구간은 같은 배열의 이웃 원소라 빈틈 없음 (taurange.py:10).
- **겹침과 끝점 (d).** 로그 헤더: near_low2 QN=0.1875, far_low QA=0.171875; near_a/b QN=0.3125, 나머지 far QA=0.28125. 모두 QA<QN.
  끝점은 q1=up(1-2δ), H(δ).hi<Smin (certfar_c.py:121-126) 이고 H((1-q)/2) 는 q∈[q1,1) 에서 감소이므로 Ψ ≤ Σ + H(δ) < 2Σ (CE:136-138). far 의 q 칸은 [QA,q1] 를 정확히 덮음 (부피 assert :159).
  c=1 닫힌 상자: 1/(1-c) 없음 (modelc.py:98, 116-120), c=1 에서 r=±q 라 1-r²=1-q²>0. 정리는 c<1 만 주장 (EXPLICIT-C.md:78) 하므로 맞다.
- **진술 (e).** 정리 X 의 c 범위 [9/16,1) 는 near 의 c 격자 [9/16,1] (닫힘) 안이다. e 범위 [1/2, E_t) 는 near (D≤0 점) 와 far ([1/2,E_HI], E_HI ≥ E_t) 가 덮는다.
  필수 1 (far 완료) 과 필수 2 (E_t>1/2) 를 빼면 진술과 인증 범위가 일치한다. 표 4.1 의 수치 (상자 수, cut 수, worst, D' 최소 8.228e-05, ȳ 최소 0.441) 는 로그와 일치.
- **독립 계산 (chk1.py, mpmath 30자리, 결과 BAD 0).**
  (i) c∈{0.5625, 0.75, 0.96875, 0.9990234375}, τ∈{0.6,1.0,1.4} 에서 modelc.tau_quantities 의 e, Σ, D 구간이 mpmath 값을 포함하고,
  τ 매개 Σ 가 A:101 의 sup (J 를 inf_μ 로 따로 계산) 과 1e-12 안에서 같음.
  (ii) sigma_lower_chord 가 4개 (c,e) × 3개 시행 k_p 에서 참 Σ 이하 (c=0.998046875 포함).
  (iii) c-상자 [9/16, 73/128], [127/128, 1] 의 세 c 에서 mpmath E_t(c) ≤ taurange E_H, e(τ_L;c) ≤ 1/2, τ_t ∈ (τ_L, τ_H).
  D 의 식 자체 (CE 3절) 와 UB ≥ Ψ 는 독립 재유도하지 않았다 (미확인, check_consistency.log 의 [수치만] 대조만 있음). far 상자의 독립 재계산은 하지 않았다.
