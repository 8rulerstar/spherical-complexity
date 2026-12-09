# 선행 확인: Boursier 2607.29330, 2604.20660 본문 (2026-12-09, 맥미니)

대상: Ising 2+p 혼합 ξ=(cq²+(1-c)q^p)/2, 0<c<1 의 1-spin-flip 안정 상태(H의 국소 최대) 고정 에너지 annealed 지수(정리 A), 스펙트럼 판정 D>0 ⇒ 전형<annealed, 전이 에너지 E_t, 3차 결손 계수, c→1 정리 N.

## 판정

겹침 없음. 두 논문 모두 대상이 양의 온도의 (일반화) TAP 자유에너지 임계점이고, H 자체의 1-flip 국소 최대, 에너지 고정 개수, annealed=quenched 문턱, outlier 판정, 3차 결손은 어느 판에도 없다. 가장 가까운 것은 "annealed 지수가 quenched보다 클 수 있다"는 일반 서술(2607.29330 §1.2)과 구형 반례 Fact C.4인데, 둘 다 다른 대상이다.

## 확인한 원문

받은 판(arxiv.org e-print TeX, scratchpad/boursier/a, b):
- 2607.29330: v1(2026-07-31)이 유일한 판. main.tex 6508줄.
- 2604.20660: v2(2026-04-23)가 최신. TAP.tex 5785줄.

### 2607.29330v1 (Large deviations for the maximum of the generalized TAP free energy)

- 설정(§1.1, main.tex 148-165): Ising 혼합 p-spin, ξ(x)=Σβ_p²x^p, Chen-Panchenko-Subag 일반화 TAP 자유에너지 F_TAP. 대상은 F_TAP 임계점(TAP 상태)이며 Hamiltonian의 1-flip 국소 최대가 아니다.
- 정리 1(main.tex 384-431): 정규 수준 f∈(f_eq,f_1)에서, 엄격 Plefka 조건 아래 "TAP 상태 존재 확률"의 지수 = Σ(f)=inf_θ[Λ(θ)−θf], Λ(θ)=θ inf_{ζ({0})≥θ} P_ζ (Parisi 범함수 제약판). 즉 개수가 아니라 존재 확률(대편차)이고, 결과 지수는 0 이하.
- §1.2 Controversies(main.tex 236-303): SUSY 공식은 일반 unsigned annealed 개수가 아니라고 답하고(부록 C 근거), annealed와 quenched TAP 복잡도가 다를 수 있다고 적음. 원문: "the annealed exponent can strictly exceed the quenched one"(main.tex 295). 이유로 E[N|N≥1]=EN/P(N≥1)을 든다. 문턱 위치, 판정식, 차수는 없음. 2604.20660의 추측 1, 2를 정정한다고 명시(main.tex 301-303).
- outlier: TAP 헤시안의 outlier 비양성은 별도 논증이 필요하다는 주의(Remark, main.tex 4664-4667), Belius-Concetti-Genovese의 작은 outlier 전인자 인용(main.tex 532-535). annealed/quenched 판정과 연결하지 않음.
- 부록 C Spherical examples(main.tex 6051-6503, 정리류 번호는 절 단위 공유 카운터라 C.1, C.2, Lemma C.3, C.4):
  - Fact C.1(6087): 구형 ξ=x⁴+x²/10, q=1/2에서 고정 반지름 annealed 지수 Σ_tot(1/2)>0, 조건부 헤시안은 음의 횡단 벌크와 양의 반지름 outlier 하나(지표 N−1).
  - Fact C.2(6236): 짝수 혼합 구형에서 Ward 항등식 아래 부호 붙은 SUSY 지수가 0.
  - Fact C.4(6395-6503): 구형 TAP에서 Σ_ann(f)>0>Σ_SUSY(f)인 예. ξ(x)=x⁸+2x², f=1.402, q=0.744, ζ_0=θ_0δ_0+(1−θ_0)δ_r(θ_0=0.0926, r=0.5356). 계산값: Σ_ann(q,f)=0.002039886…>0, θ_0(V_{ζ_0}(0)−f)=−9.116…×10⁻⁵<0, ξ''(q)(1−q)²=0.884595576…<1. 양의 기여는 Ward 식을 어겨 SUSY가 아니라고 결론. 근거는 "Direct evaluation"(수치 대입)이고 구간 인증 언급 없음.
- 3차 결손, 에너지 창에서 annealed=quenched가 깨지는 점, 1-flip, 0온도: grep(local max, flip, zero temperature, cubic, third order, BBP) 해당 없음.

### 2604.20660v2 (The Legendre structure of the TAP complexity for the Ising spin glass)

- 정리 1(TAP.tex 323-346): 두 원자 prefix ζ에 대한 TAP 임계점 annealed 개수 하계 ≥ ζ({0})(Par(ζ)−f).
- 추측 1(350-360): annealed 복잡도 = −Λ*(f). 추측 2, 3(463-489): quenched는 최상단 누적 질량 제약판의 Legendre 변환, 초거리 구조. 2607.29330이 이 둘을 정정.
- §1.3(519): Ising에서는 직교성이 깨져 2차 모멘트가 제곱 평균으로 통제되지 않는다는 일반 서술. 구체 모형·문턱 없음.
- 0온도는 Chen-Panchenko-Subag 후속(chen2021generalized)이 다뤘다는 인용(517)뿐. 1-flip, 에너지 고정 H 국소 최대, outlier 판정, 3차 결손 grep 해당 없음.

## 우리 결과와의 차이

| 항목 | Boursier | 우리 |
|---|---|---|
| 모형 | Ising 혼합 일반 ξ (C.4는 구형) | Ising 2+p, c∈(0,1) |
| 대상 | 양의 온도 TAP 임계점(연속 [-1,1]^N) | H의 1-flip 안정 상태(이산 {±1}^N), 0온도 |
| 지수 | 존재 확률 대편차(≤0), SUSY/Legendre | 고정 에너지 개수 annealed 지수(>0 영역) |
| annealed vs quenched | "다를 수 있다"는 일반 서술, 구형 annealed vs SUSY 반례 | D>0 ⇒ 전형<annealed, E_t, 3차 계수 D'³/(6V_y³) |
| c→1 | 없음 | 정리 N |

- Fact C.4의 ξ=x⁸+2x²를 정규화하면 (2x²+x⁸)/3, 즉 2성분 비율 2/3. 이는 구형 프로젝트의 예외점 (8,2/3)과 같은 비율이지만, C.4는 구형 TAP의 annealed 대 SUSY 비교이고 Ising 1-flip 결과와는 무관하다. 구형 원고 쪽 인용 문구 점검은 별건(미확인).
- 인용 방침 제안: 우리 원고에서 Boursier는 "annealed와 quenched가 Ising에서 다를 수 있다는 일반 관찰과 TAP 쪽 Legendre 구조" 배경으로만 인용. 겹침 주장 근거로 쓰지 않는다.

## McKenna-Wu 2611.08374 이후 확인

- 판: v1(2026-11-05)만 있음(arXiv abs 페이지 Submission history, 2026-12-09 조회).
- 인용: OpenAlex cited_by_count=0(2026-12-09). Semantic Scholar API는 429로 미확인.
- arXiv API 최근순 검색(abs:"spin glass" 60건, metastable+Ising, au:Boursier, au:McKenna/Kivimae, 2026-11-05 이후): 관련 새 논문 없음. 목록상 가까운 것은 2612.07384(다종 구형 Crisanti-Sommers 볼록 구조), 2611.34713(리뷰 장)이며 초록상 무관.
- Boursier 두 편을 인용한 문헌(OpenAlex): 2610.06490(Pei, TAP 상방 편차), 2610.06480(SK 자유에너지 상방 편차 5차 법칙), 2611.08374. 앞의 둘은 초록 기준 자유에너지 대편차 주제라 겹치지 않음(본문 미열람).

## 한계

- 본문 확인은 TeX 원문 grep과 해당 절 정독 범위. 2607.29330 2, 3장 증명 세부와 부록 A, B는 키워드 grep만.
- 2610.06490, 2610.06480은 초록만.
