# 2+p 조건화 방법의 일반화 가능성 조사 (2026-12-09)

표시: [확인]=파일·API 결과로 본 것, [추정]=내 판단·유도(검증 안 됨), [Num]=부동소수 수치(구간 인증 아님).

## 0. 방법의 핵심 구조 (우리 원고)
- spherical-complexity.tex:31-45, sections/phase.tex:1-36, 50-70 [확인]: 2-spin GOE M을 분리, 임계점에서의 이차 에너지 몫 a가
  annealed 최적점에서 a_c(= 틸트가 BBP 문턱에 닿는 값)를 넘으면(a_0(E_t)=a_c) annealed 값은 "M에 outlier가 있는 비전형 표본"이 지배.
  {λ_max(M)≤2+η}로 자르면 U<Σ_ann.
- SK판 (K/sk-stable-counts-v0.5/sk-stable-counts.tex:66-80, 37-39) [확인]: D=2e+V-2>0 이면 typical<annealed, e_c=0.6721329759...
- 일반화에 필요한 3요소: (i) 나머지 무질서와 독립인 이차(GOE/Wishart/Ginibre) 성분, (ii) annealed 고정에너지 공식,
  (iii) annealed 틸트가 그 행렬에 BBP outlier를 만드는 문턱이 바닥(ground) 아래.

## 1. 모형별 판정

### (a) Ising 2+p 혼합, 1-spin-flip 안정 상태(국소 최대) 고정에너지 개수: **유망, 선행 없음(확인 범위 내)**
- 구조 [추정→수치로 일부 확인]: H=√c·xᵀAx/2+H_p, A는 GOE로 H_p와 독립. 고정 x에서 (H, R=Σ_i x_i∂_iH, h_i) 결합 가우스.
  Cov(h_i,h_j)=ξ'δ_ij+ξ''/n, Cov(H,h_i)=ξ'. (H,R) 조건부로 h=r·1+√ξ'(g-ḡ1)  (ξ=(cq²+(1-c)q^p)/2, SK에서 c=1).
- annealed 고정에너지 공식(내 유도) [추정, 교차검증 됨]:
  Σ(e)=log2+sup_r{logΦ(t)+s²/2-½(e,r)M⁻¹(e,r)ᵀ}, t+s(t)=r/√ξ', s=φ/Φ, M=[[ξ,ξ'],[ξ',ξ'+ξ'']] (모두 q=1에서).
  e에 대해 최대화하면 McKenna-Wu Thm 3.1 (h=γ=0) 총 개수와 8자리 일치 (calc/check_mw.out: (c,p)=(0.9,3) 0.21668081, (0.5,4) 0.31828756, (0.3,6) 0.4129581) [확인].
  c=1에서 SK 원고의 e_c=0.6721329759 재현 (calc/ising_mix.out 1행) [확인].
- 스펙트럼 판정식 [추정]: y_i=x_i(Ax)_i. Palm 틸트 아래 ȳ=2e_2/√c, e_2=(pe-r)/(p-2) (H와 R이 e_2를 결정),
  V_y=1-(c/ξ')(1-V_g), V_g=1-s(t+s). A u1=ȳu1+√V_y u2, x^⊥ 블록은 독립 GOE ⇒ outlier ⇔ D=ȳ+V_y-2>0 (c=1이면 SK의 D).
- 수치 (calc/ising_mix.out) [Num]: E_t(c,p)와 바닥 하계 √c·P_SK(P_SK=0.76317, Parisi 수치값)를 비교.
  | p | c | e_t | Σ_ann(e_t) | annealed 영점 e0(≥P) | √c·P_SK | e_t<P 확인 |
  |3|0.99|0.6729|0.126|0.7912|0.7593|예|
  |3|0.90|0.6813|0.127|0.7955|0.7240|예|
  |3|0.80|0.6954|0.121|0.7996|0.6826|하계로는 미확인|
  |4|0.90|0.6754|0.142|0.8001|0.7240|예|
  |6|0.80|0.6677|0.188|0.8160|0.6826|예|
  |6|0.50|0.7529|0.109|0.8267|0.5396|미확인(e_t<e0)|
  c≤0.4(p=3,4)에서는 Σ_ann(e_t)<0이라 창 없음. c 0.5~0.8 구간은 P의 더 좋은 하계(Parisi 수치)가 필요.
  결론: c가 1 근처(p=3,4는 c≥0.9, p=6은 c≥0.8)에서 E_t<P, Σ_ann(E_t)>0인 창이 있음 [Num, 하계는 수치 P_SK에 의존].
- 선행 [확인]: McKenna-Wu arXiv:2611.08374v1(2026-11-05)는 Ising 혼합의 총 개수 annealed만. 고정에너지는 순수 p만(Thm 6.1),
  본문 "it is not clear how to compute energy-constrained complexity for mixed spin glasses with our methods"
  (scratchpad/prior3_cm/txt-2611.08374.txt:1213). Remark 3.6(같은 파일 :509-511): "there is no rigorous computation of the quenched
  complexity of any spherical spin glass for which it differs from the annealed one" (2026-11-05 기준 미해결 문장).
  물리: de Oliveira-Fontanari(cond-mat/9708133, 순수 p annealed), Bray-Moore(SK). Ising 혼합 1-flip 안정 상태의 quenched 물리 예측은 못 찾음(arXiv 검색만).
  비슷하지만 다른 대상: De Chirico-Leuzzi 2609.04006(SK TAP marginal 상태 quenched, 1RSB, 물리), Boursier 2604.20660(Ising 혼합 TAP 복잡도 추측).
  사용자 본인 저장소 p-spin-checks(~/Projects/gaussian-sk-energy-boundary/stable-counts/p-spin-checks/REPRODUCE.txt:1-6)는 순수 p 총 개수뿐.

### (b) 구형/이진 퍼셉트론: **불가(직접 적용), 구조 다름**
- 헤시안이 Gᵀdiag(φ'')G (Wishart형)로 φ와 G가 얽혀 "독립 이차 성분"이 없음 [추정]. 이차 활성화면 모형 자체가 이차형이라 개수 자명.
- annealed: Maillard-Ben Arous-Biroli 1912.02143(GLM 경험위험, annealed 엄밀·quenched 복제 Kac-Rice, 둘이 일반적으로 다름=물리),
  Kent-Dobias 2407.02082/2407.02092(제곱합 함수), 2510.12926(구형 퍼셉트론 위상), 2606.28298(SUSY, 퍼셉트론 annealed 예) [확인: 초록].
- 엄밀 quenched≠annealed 결과는 못 찾음.

### (c) spiked tensor PCA(구형): 순수 잡음이면 **불가**, spiked matrix-tensor면 **유망하나 2순위**
- 순수 p 잡음+스파이크: 독립 GOE 없음. Ros-Ben Arous-Biroli-Cammarota 1804.02686: quenched Kac-Rice(물리) [확인: 초록].
- spiked matrix-tensor(Sarao Mannelli 외 1902.00139: 2체 spiked Wigner + p체 spiked tensor, annealed Kac-Rice 계산) [확인: 초록]:
  2체 잡음 W가 독립 GOE이고 스파이크는 BBP 변형만 줌 ⇒ 우리 조건화가 그대로 대응(λ_max(W+λ₂vvᵀ) 전형값으로 자름) [추정].
  다만 신호와의 겹침 m이 추가 변수, annealed도 물리 수준. 엄밀 quenched 없음(확인 범위).

### (d) 다중구형·이분 구형: **유망(중), 계산 부담 큼**
- (1,1) 쌍선형 σᵀGτ 성분 = 독립 직사각 가우스 행렬, BBP형 특이값 outlier 문턱 존재(Benaych-Georges–Nadakuditi) [추정].
- annealed 혼합 이분 공식: McKenna 2105.05043(pure·mixed 모두) [확인: 초록], 다종 trivialization: Huang-Sellke 2308.09677.
  quenched=annealed(순수 (p,q), p,q≥97): Kivimae 2107.13138 [확인]. Kent-Dobias 2407.02082 다중구형은 marginal 조건화(annealed 계열, 물리).
- 헤시안이 GOE가 아니라 블록 구조라 E_t 계산에 행렬 Dyson 방정식이 필요 [추정]. 이번엔 수치 안 함.

### (e) 기타
- 연성 스핀 + GOE 2체 + 국소 퍼텐셜(Gershenzon-Lacroix-A-Chez-Toine-Raz-Subag 2206.10554, annealed): 무질서 전체가 GOE 이차항이라
  조건화가 가장 직접적. 다만 annealed는 물리 수준 [확인: 초록], 우리 방식 적용 가능성 [추정].
- 비가역 확장 Fyodorov형: Lacroix-A-Chez-Toine-Le Doussal-Ros 2611.08324(2026-11): quenched≠annealed가 비가역도 1 미만 전부에서 성립(물리) [확인: 초록].
- Kivimae-McKenna 2610.23823: 가우스 분해 가능 무질서 annealed 하계(관련성 낮음).

## 2. 선행 확인 요약
- 엄밀: 2+p 형 조건화(독립 이차 성분 스펙트럼으로 자르기)를 다른 모형에 적용한 논문 못 찾음.
  Remark 3.6 of 2611.08374 (2026-11-05)가 최신 "미해결" 문장. 그 이후(2026-11-05~12-09) arXiv 검색에서 추가 결과 없음(검색어: quenched complexity, local optima SK, bipartite/multispecies, spiked tensor, perceptron, 저자 Kent-Dobias/Kivimae/McKenna/Subag/Sellke/Ben Arous/Fyodorov/Montanari).
- 물리: KD 2306.12752(구형 혼합에서 quenched≠annealed 조건), KDK 2207.06161, KD 2606.28298(SUSY, quenched로 확장 가능하다고만), De Chirico-Leuzzi 2609.04006(SK TAP), Ros 외 1804.02686, Maillard 외 1912.02143.
- GitHub (gh_repos.txt, gh_code.txt): 관련 저장소는 사용자 본인 것과 sphinxteam/spiked_matrix-tensor(동역학 적분기)뿐.
- 한계: Google Scholar·Zenodo·MathSciNet 미검색. 물리 쪽 Ising 혼합 1-flip quenched 예측 부재는 arXiv 검색 범위에서만.

## 3. 추천
1순위 (a) Ising 2+p 고정에너지 국소 최대. 이유: SK 원고의 장치(전체 큐브 가우스 집중, D 판정, 3차 결손)가 그대로 이어지고,
annealed 공식이 McKenna-Wu 총 개수와 일치하며, MW가 혼합 고정에너지를 명시적으로 못 한다고 씀.
첫 단계: (1) 위 annealed 공식의 엄밀 유도(2변수 (e,r) 조건화, Ising p-spin 공분산 1/n 보정 처리) 문서화,
(2) D=ȳ+V_y-2>0에서 상계 엄밀 감소(SK의 reweighted-matrix 논증에 독립 H_p를 annealed로 붙이기),
(3) c∈[0.5,0.9]에서 P 하계(Parisi 수치 또는 1RSB 하계) 확보로 창 확대.
2순위 spiked matrix-tensor (c').

## 4. 파일
- calc/ising_mix.py, calc/ising_mix.out (문턱 스캔), calc/check_mw.py, calc/check_mw.out (MW 교차검증), calc/dbg.py
- parse.py, abs.py, q.sh (arXiv API 조회·파싱), dl/*.xml (arXiv API 응답, 원자료), gh_repos.txt, gh_code.txt
