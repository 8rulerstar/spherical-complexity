# 선행 연구·인용 후보 전수조사: 2026-08-31 이전 문헌 (2026-12-09)

대상: Ising 2+p 혼합 ξ=(cq²+(1-c)q^p)/2, 0<c<1 의 1-spin-flip 안정 상태(국소 최대).
(a) 고정 에너지 annealed 지수, (b) 독립 GOE 이차 성분의 BBP outlier 판정 D>0 ⇒ 전형<annealed, E_t, 3차 결손 계수,
(c) 쌍 조건 2차 모멘트로 전형=annealed와 구간 인증, (d) c→1 섭동, (e) 홀수 p 1RSB 예측.

범위: 2026-08-31 이전 공개분. 2026-09-01 이후(McKenna-Wu 2611.08374, De Chirico-Leuzzi 2609.04006, Lacroix-A-Chez-Toine 외 2611.08324,
Kivimae-McKenna 2610.23823, Pei 2610.06490 등)는 다른 조사 담당이라 다루지 않는다(기인용 여부만 아래 "기인용 목록"에 적음).

표기
- 판정: 선행(같은 질문의 일부를 이미 답함) / 방법 출처 / 배경 / 경쟁(같은 대상을 다른 방식으로, 또는 겹칠 수 있는 결과).
- 확인 수준: 원문(arXiv TeX 소스를 받아 해당 문장을 grep·정독) / 초록 / 메타데이터만(DOI·arXiv·서지만 API로 확인, 내용은 내 기억 기반이라 [추정]).
- 기인용: SK 원고 v0.5(codex-outputs/overnight-2026-12-08/K/sk-stable-counts-v0.5/sk-stable-counts.tex, sections/*.tex) 또는
  구형 원고 v3(~/Projects/spherical-complexity/K/spherical-complexity-v3/references.tex)에 이미 있음. "기인용(SK)", "기인용(구형)"으로 구분.
- 메타데이터 출처: arXiv API(id_list, 검색), OpenAlex(DOI 조회·검색), Crossref(검색, BibTeX 변환). 원자료는
  <scratchpad>/prior_full/ (dl/ 원문, bib/ Crossref BibTeX).
  일부 원문은 같은 scratchpad의 lit/(이전 세션에서 받은 arXiv 소스)에서 읽었다.

## 0. 결론 먼저

- 2026-08-31 이전 문헌 중 우리 결과 (a)~(e) 어느 하나라도 Ising 혼합(0<c<1)에 대해 이미 담은 것은 찾지 못했다(확인 범위 내).
- 다만 기존 survey/REPORT.md의 서술 하나를 고쳐야 한다. de Oliveira-Fontanari 1997(cond-mat/9708133)은 "순수 p annealed"만이 아니라,
  고정 에너지 쌍 개수 ⟨M(q,ε)⟩(즉 2차 모멘트)를 물리 수준으로 계산해 h=0에서 q_t=0이 깨지는 에너지를 p=2에서 ε=-0.672,
  p=3에서 ε=-0.792(불연속 점프)로 보고한다(land.tex 211, 574-590, 632, 647행). 이는 우리 (c)의 c=1, c=0 끝점에 해당하는 물리 선행이다.
  혼합(0<c<1), BBP 판정, 3차 결손, 엄밀성은 없다. 선행 판정 자체("혼합에는 없음")는 바뀌지 않지만 원고에서 인용해야 한다.
- 가장 가까운 선행 3편: de Oliveira-Fontanari 1997(물리, 순수 p, annealed+쌍), Dandi-Gamarnik-Zdeborová 2023(엄밀, 2체만, E_cor≈-0.672에서
  2차 모멘트 실패), Addario-Berry-Devroye-Lugosi-Oliveira 2019(엄밀, SK annealed 총 개수와 에너지 집중). 자세한 차이는 6절.

## 1. Ising 국소 최적·준안정 상태 개수

| 저자 | 연도 | 제목 | DOI / arXiv | 판정 | 연결 | 확인 |
|---|---|---|---|---|---|---|
| Tanaka, Edwards | 1980 | Analytic theory of the ground state properties of a spin glass. I. Ising spin glass | 10.1088/0305-4608/10/12/017 | 선행(물리, SK) | c=1 annealed 1-flip 개수 | 메타데이터만, 기인용(SK) |
| Bray, Moore | 1980 | Metastable states in spin glasses | 10.1088/0022-3719/13/19/002 | 선행(물리, SK) | c=1 annealed/quenched 준안정 개수 | 메타데이터만, 기인용(SK) |
| Bray, Moore | 1980 | Broken replica symmetry and metastable states in spin glasses | 10.1088/0022-3719/13/31/006 | 선행(물리, SK) | c=1 quenched 계산 | 메타데이터만, 기인용(SK) |
| Bray, Moore | 1981 | Metastable states in the solvable spin glass model | 10.1088/0305-4470/14/9/012 | 선행(물리, SK) | c=1 | 메타데이터만, 기인용(SK) |
| Bray, Moore | 1981 | Metastable states in spin glasses with short-ranged interactions | 10.1088/0022-3719/14/9/016 | 배경 | 단거리 | 메타데이터만, 기인용(SK) |
| Bray, Moore | 1981 | Metastable states, internal field distributions and magnetic excitations in spin glasses | 10.1088/0022-3719/14/19/013 | 선행(물리, SK) | c=1 E_t≈-0.672(Dandi 외가 이 문헌의 값으로 인용, 2305.03591 tex 502행) | 메타데이터만, 기인용(SK) |
| Roberts | 1981 | Metastable states and innocent replica theory in an Ising spin glass | 10.1088/0022-3719/14/21/018 | 선행(물리, SK) | c=1 quenched, de Oliveira-Fontanari가 q̂ 소멸 ε>-0.672로 인용 | 메타데이터만, 기인용(SK) |
| De Dominicis, Gabay, Garel, Orland | 1980 | White and weighted averages over solutions of TAP equations for the SK spin glass | 10.1051/jphys:01980004109092300 | 배경 | TAP 해 개수(양의 온도) | 메타데이터만 |
| Gross, Mézard | 1984 | The simplest spin glass | 10.1016/0550-3213(84)90237-2 | 배경 | Ising p-spin p→∞(REM 극한), (e) 1RSB | 메타데이터만 |
| Gardner | 1985 | Spin glasses with p-spin interactions | 10.1016/0550-3213(85)90374-8 | 배경 | Ising 순수 p 1RSB·Gardner 전이, (e) | 메타데이터만 |
| Evans | 1993 | Correlations between metastable states in spin glasses | 10.1103/PhysRevB.48.3515 | 배경 | 준안정 상태 쌍 상관(SK) | 메타데이터만, 기인용(SK) |
| Dean | 1994 | On the metastable states of the zero-temperature SK model | 10.1088/0305-4470/27/23/006 | 배경(물리, SK) | c=1 0온도 준안정 상태, de Oliveira-Fontanari가 방법 출처로 인용(land.tex 188, 830행) | 메타데이터만 |
| Parisi, Potters | 1995 | On the number of metastable states in spin glasses | 10.1209/0295-5075/32/1/003, cond-mat/9506049 | 배경 | 준안정 개수(물리) | 메타데이터만 |
| **de Oliveira, Fontanari** | 1997 | Landscape statistics of the p-spin Ising model | 10.1088/0305-4470/30/24/010, cond-mat/9708133 | **선행(물리, 순수 p)** | (a) 순수 p 고정 에너지 annealed, (c) 쌍 개수 ⟨M(q,ε)⟩로 2차 모멘트, p=2 -0.672, p=3 -0.792 점프 | **원문** |
| de Oliveira, Fontanari | 1999 | Replica analysis of the p-spin interaction Ising spin-glass model | 10.1088/0305-4470/32/12/004, cond-mat/9808146 | 배경 | 평형 열역학(장 h), 준안정 개수 아님. 1997의 q_t 점프를 인용(termo.tex 138행) | 원문(도입부) |
| de Oliveira, Fontanari, Stadler | 1999 | Metastable states in short-ranged p-spin glasses | 10.1088/0305-4470/32/50/302, cond-mat/9908439 | 배경 | 단거리 p-spin 준안정 상태 | 메타데이터만 |
| Dean | 2000 | Metastable states of spin glasses on random thin graphs | 10.1007/s100510051151, cond-mat/9912240 | 배경 | 희소 그래프 준안정 개수 | 메타데이터만 |
| Cherrier, Dean, Lefèvre | 2003 | Role of the interaction matrix in mean-field spin glass models | 10.1103/PhysRevE.67.046112, cond-mat/0211695 | 배경 | 상호작용 행렬 스펙트럼과 준안정 개수(물리), (b)와 주제 인접 [추정] | 메타데이터만 |
| Parisi | 2006 | Computing the number of metastable states in infinite-range models | cond-mat/0602349 | 배경 | 강의 노트성 개관 | 메타데이터만 |
| Eastham, Blythe, Bray, Moore | 2006 | Mechanism for the failure of the Edwards hypothesis in the SK spin glass | 10.1103/PhysRevB.74.020406, cond-mat/0601402 | 배경 | SK 1-flip 안정 상태와 동역학 | 메타데이터만 |
| Horner | 2007 | Time dependent local field distribution and metastable states in the SK-spin-glass | 10.1140/epjb/e2008-00017-1, 0707.2714 | 배경 | SK 동역학이 도달하는 준안정 상태 | 메타데이터만 |
| Sharma, Yeo, Moore | 2016 | The metastable minima of the Heisenberg spin glass in a random magnetic field | 10.1103/PhysRevE.94.052143, 1607.04724 | 배경 | 벡터 스핀 | 메타데이터만, 기인용(SK) |
| Schnabel, Janke | 2018 | Distribution of metastable states of Ising spin glasses | 10.1103/PhysRevB.97.174204, 1802.04514 | 배경 | SK 0온도 quenched 예측과 수치 | 메타데이터만, 기인용(SK) |
| Addario-Berry, Devroye, Lugosi, Oliveira (ADLO) | 2019 | Local optima of the Sherrington-Kirkpatrick Hamiltonian | 10.1063/1.5020662, 1712.07775 | 선행(엄밀, SK) | c=1의 (a) 총 개수 annealed와 국소 최적 에너지 집중 | 원문, 기인용(SK) |
| Bernaschi, Billoire, Maiorano, Parisi, Ricci-Tersenghi | 2020 | Strong ergodicity breaking in aging of mean-field spin glasses | 10.1073/pnas.1910936117, 1906.11195 | 배경 | SK 동역학 끝점 에너지 | 메타데이터만 |
| Song, Gheissari, Newman, Stein | 2020 | Local minima in disordered mean-field ferromagnets | 10.1007/s10955-019-02480-4, 1910.11862 | 배경 | 강자성 무질서, 국소 최소 탐색 | 메타데이터만 |
| Gamarnik, Li | 2018 | On the max-cut of sparse random graphs | 10.1002/rsa.20738, 1411.1698 | 방법 출처 | 희소 그래프 국소 최대 컷의 1·2차 모멘트(Dandi 외의 기법 원천, 2305.03591 tex 583행) | 메타데이터만 |
| Ferber, Kwan, Narayanan, Sah, Sawhney | 2022 | Friendly bisections of random graphs | 10.1090/cams/13, 2105.13337 | 배경 | 1-flip 안정 이등분 존재 | 메타데이터만 |
| Behrens, Arpino, Kivva, Zdeborová | 2022 | (Dis)assortative partitions on random regular graphs | 10.1088/1751-8121/ac8b46, 2202.10379 | 배경 | 1-flip 안정 분할(물리 1RSB) | 메타데이터만 |
| **Dandi, Gamarnik, Zdeborová** | 2023 | Maximally-stable local optima in random graphs and spin glasses | 2305.03591 | **선행(엄밀, 2체만)** | c=1: E_cor(0)≈-0.672에서 2차 모멘트 실패(우리 (c)의 SK판), h-안정 | **원문**, 기인용(SK) |
| Minzer, Sah, Sawhney | 2024 | On perfectly friendly bisections of random graphs | 10.1214/24-aop1696, 2305.03543 | 배경 | 2차 모멘트로 완전 안정 이등분 | 메타데이터만, 기인용(SK) |
| Erba, Behrens, Krzakala, Zdeborová | 2024 | Quenches in the Sherrington-Kirkpatrick model | 10.1088/1742-5468/ad685a, 2405.04267 | 배경 | SK 0온도 동역학 끝점, annealed DMFT | 원문(grep) |
| Gamarnik, Jagannath, Kızıldağ | 2025 | Shattering in the Ising p-spin glass model | 10.1007/s00440-025-01414-4, 2307.07461 | 방법 출처·배경 | 순수 Ising p, 고에너지 집합 크기의 2차 모멘트=1차²(큰 p), 국소 최적 아님 | 원문 |
| El Alaoui | 2025 | Near-optimal shattering in the Ising pure p-spin and rarity of solutions returned by stable algorithms | 10.1016/j.spa.2025.104792, 2412.03511 | 배경 | 순수 Ising p 군집 | 메타데이터만 |
| Huang, Sellke | 2025 | Strong low degree hardness for stable local optima in spin glasses | 2501.06427 | 배경(5갈래와 공유) | 안정 국소 최적의 알고리즘 난이도, 개수 공식 없음 | 원문(grep), 기인용(SK) |
| Angelini·Ricci-Tersenghi 계열 | - | (Ising 국소 최소 개수 직접 결과) | - | 해당 없음 | arXiv·OpenAlex 검색에서 Ising 혼합 1-flip 개수 결과는 못 찾음. Bernaschi 외 2020만 기재 | - |
| Bashiri | - | - | - | 해당 없음 | arXiv 저자 검색: Kaveh Bashiri는 연속 평균장 준안정성(1910.11828 등)뿐, Ising 국소 최적 개수 아님 | 메타데이터만 |

## 2. 엄밀 복잡도

| 저자 | 연도 | 제목 | DOI / arXiv | 판정 | 연결 | 확인 |
|---|---|---|---|---|---|---|
| Fyodorov | 2004 | Complexity of random energy landscapes, glass transition, and absolute value of the spectral determinant of random matrices | 10.1103/PhysRevLett.92.240601 | 배경 | Kac-Rice와 GOE 행렬식 | 메타데이터만 |
| Bray, Dean | 2007 | Statistics of critical points of Gaussian fields on large-dimensional spaces | 10.1103/PhysRevLett.98.150201, cond-mat/0611023 | 배경 | 임계점 통계 | 메타데이터만 |
| Auffinger, Ben Arous, Černý | 2013 | Random matrices and complexity of spin glasses | 10.1002/cpa.21422, 1003.1129 | 배경 | 구형 순수 p annealed 복잡도(우리 (a)의 구형 원형) | 메타데이터만, 기인용(구형) |
| Auffinger, Ben Arous | 2013 | Complexity of random smooth functions on the high-dimensional sphere | 10.1214/13-AOP862, 1110.5872 | 배경 | 구형 혼합 annealed | 메타데이터만, 기인용(구형) |
| Fyodorov, Le Doussal | 2014 | Topology trivialization and large deviations for the minimum in the simplest random optimization | 10.1007/s10955-013-0838-1, 1304.0024 | 배경 | 위상 자명화 | 메타데이터만 |
| Fyodorov | 2013 | High-dimensional random fields and random matrix theory | 1307.2379 | 배경 | 개관 | 메타데이터만 |
| Subag | 2017 | The complexity of spherical p-spin models: a second moment approach | 10.1214/16-AOP1139, 1504.02251 | 방법 출처 | (c) 2차 모멘트로 quenched=annealed(구형 순수 p) | 메타데이터만, 기인용(구형) |
| Jagannath, Tobasco | 2018 | Bounds on the complexity of replica symmetry breaking for spherical spin glasses | 10.1090/proc/13875, 1607.02134 | 배경 | 1RSB 판정 경계, (e) | 메타데이터만 |
| Auffinger, Chen | 2018 | On the energy landscape of spherical spin glasses | 10.1016/j.aim.2018.03.028, 1702.08906 | 배경 | 구형 바닥·임계점 | 메타데이터만 |
| Ben Arous, Subag, Zeitouni | 2020 | Geometry and temperature chaos in mixed spherical spin glasses at low temperature | 10.1002/cpa.21875, 1804.10573 | 방법 출처 | 순수 p 근방 혼합의 2차 모멘트, (d) 섭동형 | 메타데이터만, 기인용(구형) |
| Chen, Sen | 2017 | Parisi formula, disorder chaos and fluctuation for the ground state energy in the spherical mixed p-spin models | 10.1007/s00220-016-2808-3, 1512.08492 | 배경 | 바닥 에너지 | 메타데이터만, 기인용(구형) |
| Subag, Zeitouni | 2021 | Concentration of the complexity of spherical pure p-spin models at arbitrary energies | 10.1063/5.0070582, 2109.03163 | 방법 출처 | 고정 에너지 quenched=annealed(구형 순수 p) | 메타데이터만, 기인용(구형) |
| Belius, Černý, Nakajima, Schmidt | 2021 | Triviality of the geometry of mixed p-spin spherical Hamiltonians with external field | 10.1007/s10955-021-02855-6, 2104.06345 | 배경 | 구형 혼합 외장 | 메타데이터만 |
| **Belius, Schmidt** | 2022 | Complexity of local maxima of given radial derivative for mixed p-spin Hamiltonians | 2207.14361 | **경쟁(구형 혼합)** | 반지름 미분 고정이면 모든 ξ에서 2차≈1차², 고정 에너지는 "very special mixed p-spin models"에서만 성립한다고 서술(rad_deriv.tex 139, 153행) | **원문**, 기인용(구형) |
| Ben Arous, Bourgade, McKenna | 2022 | Exponential growth of random determinants beyond invariance | 10.2140/pmp.2022.3.731, 2105.05000 | 배경 | 비불변 행렬식 | 메타데이터만 |
| Ben Arous, Bourgade, McKenna | 2023 | Landscape complexity beyond invariance and the elastic manifold | 10.1002/cpa.22146, 2105.05051 | 배경 | 비불변 Kac-Rice | 메타데이터만 |
| Kivimae | 2023 | The ground state energy and concentration of complexity in spherical bipartite models | 10.1007/s00220-023-04733-6, 2107.13138 | 배경 | 이분 구형 quenched=annealed | 메타데이터만 |
| McKenna | 2024 | Complexity of bipartite spherical spin glasses | 10.1214/22-AIHP1327, 2105.05043 | 배경 | 이분 구형 annealed | 메타데이터만 |
| Ben Arous, Fyodorov, Khoruzhenko | 2021 | Counting equilibria of large complex systems by instability index | 10.1073/pnas.2023719118, 2008.00690 | 배경 | 비가역 | 메타데이터만 |
| Chen, Panchenko, Subag | 2022 | Generalized TAP free energy | 10.1002/cpa.22040, 1812.05066 | 배경 | Ising 혼합 TAP | 메타데이터만 |
| Chen, Panchenko, Subag | 2020 | The generalized TAP free energy II | 10.1007/s00220-020-03887-x, 1903.01030 | 배경 | 0온도 TAP(Ising 혼합) | 메타데이터만 |
| Gershenzon, Lacroix-A-Chez-Toine, Raz, Subag, Zeitouni | 2023 | On-site potential creates complexity in systems with disordered coupling | 10.1103/PhysRevLett.130.237103, 2206.10554 | 배경 | GOE 이차 결합+국소 퍼텐셜 | 메타데이터만 |
| Auffinger, Zhou | 2025 | The spherical p+s spin glass at zero temperature | 10.1007/s00220-025-05487-z, 2209.03866 | 배경 | 구형 2성분 0온도 RSB, (e) | 메타데이터만, 기인용(구형) |
| Huang, Sellke | 2026 | Strong topological trivialization of multi-species spherical spin glasses | 10.1214/25-AOP1785, 2308.09677 | 배경 | 다종 자명화 | 메타데이터만 |
| Subag | 2024 | Free energy landscapes in spherical spin glasses | 10.1215/00127094-2023-0033, 1804.10576 | 배경 | | 메타데이터만 |
| Subag | 2021 | Following the ground states of full-RSB spherical spin glasses | 10.1002/cpa.21922, 1812.04588 | 배경 | | 메타데이터만, 기인용(구형) |
| Sellke | 2025 | On marginal stability in low temperature spherical spin glasses | 2409.15728 | 배경 | | 메타데이터만, 기인용(구형) |
| Boursier | 2026 | The Legendre structure of the TAP complexity for the Ising spin glass | 2604.20660 | 배경 | Ising TAP annealed 하계, 1-flip 아님 | 원문(PRIOR-BOURSIER.md), 기인용(구형·SK) |
| Boursier | 2026 | Large deviations for the maximum of the generalized TAP free energy | 2607.29330 | 배경 | "annealed exponent can strictly exceed the quenched one" 일반 서술(main.tex 295), TAP | 원문(PRIOR-BOURSIER.md) |
| Auffinger, Chen | 2017 | Parisi formula for the ground state energy in the mixed p-spin model | 1606.05335 | 방법 출처 | 0온도 Parisi(바닥 비교 √c·P_SK의 근거 후보) | 메타데이터만, 기인용(SK) |

## 3. 2+p 혼합 물리, 1RSB 복잡도, m 응축, SUSY/BRST

| 저자 | 연도 | 제목 | DOI / arXiv | 판정 | 연결 | 확인 |
|---|---|---|---|---|---|---|
| Rieger | 1992 | The number of solutions of the TAP equations for p-spin-interaction spin glasses | 10.1103/PhysRevB.46.14655, cond-mat/9208015 | 배경 | Ising 순수 p TAP 해 개수 | 메타데이터만 |
| Kurchan, Parisi, Virasoro | 1993 | Barriers and metastable states as saddle points in the replica approach | 10.1051/jp1:1993217 | 배경 | 복제 방법 복잡도, (e) | 메타데이터만 |
| Monasson | 1995 | Structural glass transition and the entropy of the metastable states | 10.1103/PhysRevLett.75.2847, cond-mat/9503166 | 방법 출처(물리) | m 매개 복잡도, (e) m*=3U/W 형 응축 | 메타데이터만 |
| Franz, Parisi | 1995 | Recipes for metastable states in spin glasses | 10.1051/jp1:1995201, cond-mat/9503167 | 배경 | 준안정 상태 구성 | 메타데이터만 |
| Crisanti, Sommers | 1995 | TAP approach to the spherical p-spin spin glass model | 10.1051/jp1:1995164 | 배경 | | 메타데이터만 |
| Cavagna, Giardina, Parisi | 1997 | An investigation of the hidden structure of states in a mean-field spin-glass model | 10.1088/0305-4470/30/20/009, cond-mat/9706027 | 배경 | 구형 p 복잡도 | 메타데이터만 |
| Montanari, Ricci-Tersenghi | 2003 | On the nature of the low-temperature phase in discontinuous mean-field spin glasses | 10.1140/epjb/e2003-00174-7, cond-mat/0301591 | 배경 | Ising p-spin 1RSB 안정성·Gardner, (e) | 메타데이터만 |
| Cavagna, Giardina, Parisi, Mézard | 2003 | On the formal equivalence of the TAP and thermodynamic methods in the SK model | 10.1088/0305-4470/36/5/301, cond-mat/0210665 | 배경 | | 메타데이터만 |
| Annibale, Cavagna, Giardina, Parisi | 2003 | Supersymmetric complexity in the Sherrington-Kirkpatrick model | 10.1103/PhysRevE.68.061103, cond-mat/0304698 | 배경 | SUSY/BRST | 메타데이터만 |
| Crisanti, Leuzzi, Parisi, Rizzo | 2003 | Complexity in the SK model in the annealed approximation | 10.1103/PhysRevB.68.174401, cond-mat/0307082 | 배경 | SK TAP annealed | 메타데이터만 |
| Crisanti, Leuzzi, Parisi, Rizzo | 2004 | Quenched computation of the dependence of complexity on the free energy in the SK model | 10.1103/PhysRevB.70.064423, cond-mat/0309256 | 배경 | SK TAP quenched | 메타데이터만 |
| Crisanti, Leuzzi, Parisi, Rizzo | 2004 | Spin-glass complexity | 10.1103/PhysRevLett.92.127203, cond-mat/0307543 | 배경 | | 메타데이터만 |
| Aspelmeier, Bray, Moore | 2004 | Complexity of Ising spin glasses | 10.1103/PhysRevLett.92.087203, cond-mat/0309113 | 배경 | SK TAP 복잡도 | 메타데이터만 |
| Cavagna, Giardina, Parisi | 2004 | Numerical study of metastable states in Ising spin glasses | 10.1103/PhysRevLett.92.120603, cond-mat/0312534 | 배경 | | 메타데이터만 |
| Annibale, Gualdi, Cavagna | 2004 | Coexistence of supersymmetric and supersymmetry-breaking states in spherical spin-glasses | 10.1088/0305-4470/37/47/001, cond-mat/0406466 | 배경 | 구형 3+4 | 메타데이터만, 기인용(구형) |
| Crisanti, Leuzzi, Rizzo | 2005 | Complexity in mean-field spin-glass models: Ising p-spin | 10.1103/PhysRevB.71.094202, cond-mat/0406649 | 배경 | Ising 순수 p TAP 복잡도(T=0.5 등 양의 온도), "annealed complexity is exact"(IsPspin.tex 967-969행) | 원문(grep) |
| Rizzo | 2005 | TAP complexity, the cavity method and supersymmetry | 10.1088/0305-4470/38/15/005, cond-mat/0403261 | 배경 | | 메타데이터만 |
| Crisanti, Leuzzi | 2006 | Spherical 2+p spin-glass model: an analytically solvable model with a glass-to-glass transition | 10.1103/PhysRevB.73.014412, cond-mat/0505748 | 배경 | 구형 2+p 상도(이름의 원천) | 메타데이터만, 기인용(구형) |
| Crisanti, Leuzzi | 2007 | Amorphous-amorphous transition and the two-step replica symmetry breaking phase | 10.1103/PhysRevB.76.184417, 0705.3175 | 배경 | 구형 2+p 2RSB | 메타데이터만 |
| Müller, Leuzzi, Crisanti | 2006 | Marginal states in mean-field glasses | 10.1103/PhysRevB.74.134431, cond-mat/0607613 | 배경 | | 메타데이터만, 기인용(SK) |
| Ros, Ben Arous, Biroli, Cammarota | 2019 | Complex energy landscapes in spiked-tensor and simple glassy models | 10.1103/PhysRevX.9.011003, 1804.02686 | 배경 | quenched Kac-Rice(물리) | 메타데이터만 |
| Maillard, Ben Arous, Biroli | 2020 | Landscape complexity for the empirical risk of generalized linear models | 1912.02143 | 배경 | | 메타데이터만 |
| Folena, Franz, Ricci-Tersenghi | 2020 | Rethinking mean-field glassy dynamics and its relation with the energy landscape: the surprising case of the spherical mixed p-spin model | 10.1103/PhysRevX.10.031045, 1903.01421 | 배경 | 구형 혼합 동역학 | 메타데이터만 |
| Kent-Dobias, Kurchan | 2021 | Complex complex landscapes | 10.1103/PhysRevResearch.3.023064, 2012.06299 | 배경 | | 메타데이터만 |
| Kent-Dobias, Kurchan | 2023 | How to count in hierarchical landscapes: a full solution to mean-field complexity | 10.1103/PhysRevE.107.064111, 2207.06161 | 배경 | 구형 혼합 quenched 복잡도(물리) | 메타데이터만, 기인용(구형) |
| Kent-Dobias | 2023 | When is the average number of saddle points typical? | 10.1209/0295-5075/acf521, 2306.12752 | 경쟁(물리, 구형) | 구형 혼합에서 quenched≠annealed 조건(우리 (b)의 구형 물리판) | 메타데이터만, 기인용(구형) |
| Kent-Dobias | 2024 | Conditioning the complexity of random landscapes on marginal optima | 10.1103/PhysRevE.110.064148, 2407.02082 | 배경 | | 메타데이터만 |
| Kent-Dobias | 2024 | Algorithm-independent bounds on complex optimization through the statistics of marginal optima | 2407.02092 | 배경 | | 메타데이터만 |
| Ros, Fyodorov | 2023 | The high-dimensional landscape paradigm: spin-glasses, and beyond | 10.1142/9789811273926_0006, 2209.07975 | 배경 | 개관 | 메타데이터만 |
| Kent-Dobias | 2026 | Stationary point complexity via minimal supersymmetry breaking | 2606.28298 | 배경 | SUSY, quenched 확장 언급(REPORT.md) | 초록(이전 조사) |
| Ising 2+p 물리 | - | - | - | 해당 없음 | OpenAlex·Crossref·arXiv 검색("2+p" Ising, mixed p-spin Ising metastable)에서 Ising 2+p 준안정 개수 물리 계산 못 찾음 | - |

## 4. 방법 출처

| 저자 | 연도 | 제목 | DOI / arXiv | 판정 | 연결 | 확인 |
|---|---|---|---|---|---|---|
| Baik, Ben Arous, Péché | 2005 | Phase transition of the largest eigenvalue for nonnull complex sample covariance matrices | 10.1214/009117905000000233, math/0403022 | 방법 출처 | BBP 문턱, (b) | 메타데이터만 |
| Péché | 2006 | The largest eigenvalue of small rank perturbations of Hermitian random matrices | 10.1007/s00440-005-0466-z | 방법 출처 | 변형 Wigner outlier | 메타데이터만 |
| Féral, Péché | 2007 | The largest eigenvalue of rank one deformation of large Wigner matrices | 10.1007/s00220-007-0209-3, math/0605624 | 방법 출처 | 랭크 1 변형 Wigner의 outlier 문턱, (b) 판정 D>0의 직접 근거 후보 | 메타데이터만 |
| Maïda | 2007 | Large deviations for the largest eigenvalue of rank one deformations of Gaussian ensembles | 10.1214/EJP.v12-438, math/0609738 | 방법 출처 | 랭크 1 변형 GOE 최대 고유값 대편차, (b) 절단 상계 | 메타데이터만 |
| Capitaine, Donati-Martin, Féral | 2012 | Central limit theorems for eigenvalues of deformations of Wigner matrices | 10.1214/10-AIHP410, 0903.4740 | 방법 출처 | | 메타데이터만 |
| Benaych-Georges, Nadakuditi | 2011 | The eigenvalues and eigenvectors of finite, low rank perturbations of large random matrices | 10.1016/j.aim.2011.02.007, 0910.2120 | 방법 출처 | 저랭크 변형 outlier 일반 | 메타데이터만 |
| Knowles, Yin | 2013 | The isotropic semicircle law and deformation of Wigner matrices | 10.1002/cpa.21450, 1110.6449 | 방법 출처 | | 메타데이터만 |
| Ben Arous, Guionnet | 1997 | Large deviations for Wigner's law and Voiculescu's non-commutative entropy | 10.1007/s004400050119 | 방법 출처 | 경험 분포 대편차 | 메타데이터만 |
| Ben Arous, Dembo, Guionnet | 2001 | Aging of spherical spin glasses | 10.1007/PL00008774 | 방법 출처 | GOE 최대 고유값 대편차 [추정, 본문 미확인] | 메타데이터만 |
| Anderson, Guionnet, Zeitouni | 2010 | An introduction to random matrices | 10.1017/CBO9780511801334 | 방법 출처 | GOE 기본 사실(HANDOFF §30: "AGZ 정리 번호 미확인") | 메타데이터만 |
| Borell | 1975 | The Brunn-Minkowski inequality in Gauss space | 10.1007/BF01425510 | 방법 출처 | 가우스 집중 | 메타데이터만, 기인용(구형) |
| Tsirelson(Cirel'son), Ibragimov, Sudakov | 1976 | Norms of Gaussian sample functions | 10.1007/BFb0077482 | 방법 출처 | 가우스 집중(TIS) | 메타데이터만 |
| Ledoux | 2001 | The concentration of measure phenomenon | 10.1090/surv/089 | 방법 출처 | 집중 교과서(OpenAlex 연도 2005로 표기, 원판 2001 [추정]) | 메타데이터만 |
| Caffarelli | 2000 | Monotonicity properties of optimal transportation and the FKG and related inequalities | 10.1007/s002200000257 | 방법 출처 | 축약 정리(가우스 조건화 후 로그오목) | 메타데이터만 |
| Fathi, Gozlan, Prodhomme | 2019 | A proof of the Caffarelli contraction theorem via entropic regularization | 1904.06053 | 방법 출처 | | 메타데이터만, 기인용(SK) |
| Prékopa | 1973 | On logarithmic concave measures and functions | (출판사 기록) | 방법 출처 | | 기인용(SK) |
| Aizenman, Peled, Schenker, Shamis, Sodin | 2017 | Matrix regularizing effects of Gaussian perturbations | 10.1142/S0219199717500286 | 방법 출처 | | 기인용(구형) |
| Azaïs, Wschebor | 2009 | Level sets and extrema of random processes and fields | 10.1002/9780470434642 | 방법 출처 | Kac-Rice | 기인용(구형) |
| Achlioptas, Moore | 2006 | Random k-SAT: two moments suffice to cross a sharp threshold | 10.1137/S0097539703434231, cond-mat/0310227 | 방법 출처 | 2차 모멘트 일반(조합) | 메타데이터만 |
| Tucker | 2002 | A rigorous ODE solver and Smale's 14th problem | 10.1007/s002080010018 | 방법 출처 | 구간 산술 컴퓨터 증명 관례 | 메타데이터만 |
| Tucker | 2011 | Validated numerics: a short introduction to rigorous computations | 10.1515/9781400838974 | 방법 출처 | 구간 산술 교과서 | 메타데이터만 |
| Johansson | 2017 | Arb: efficient arbitrary-precision midpoint-radius interval arithmetic | 10.1109/TC.2017.2690633, 1611.02831 | 방법 출처 | Arb/FLINT | 메타데이터만 |

## 5. 알고리즘·동역학, Parisi 공식

| 저자 | 연도 | 제목 | DOI / arXiv | 판정 | 연결 | 확인 |
|---|---|---|---|---|---|---|
| Talagrand | 2006 | The Parisi formula | 10.4007/annals.2006.163.221 | 배경 | P_SK 비교(바닥) | 메타데이터만, 기인용(SK, 링크) |
| Guerra | 2003 | Broken replica symmetry bounds in the mean field spin glass model | cond-mat/0205123 | 배경 | | 기인용(SK) |
| Panchenko | 2013 | The Sherrington-Kirkpatrick model | 10.1007/978-1-4614-6289-7 | 배경 | | 메타데이터만 |
| Panchenko | 2014 | The Parisi formula for mixed p-spin models | 10.1214/12-AOP800, 1112.4409 | 배경 | 혼합 Ising Parisi, c<1 바닥 | 메타데이터만 |
| Auffinger, Chen | 2015 | The Parisi formula has a unique minimizer | 10.1007/s00220-014-2254-z, 1402.5132 | 배경 | | 메타데이터만 |
| Auffinger, Chen, Zeng | 2020 | The SK model is infinite step replica symmetry breaking at zero temperature | 1703.06872 | 배경 | | 메타데이터만 |
| Dembo, Montanari, Sen | 2017 | Extremal cuts of sparse random graphs | 10.1214/15-AOP1084, 1503.03923 | 배경 | | 메타데이터만 |
| Chen, Gamarnik, Panchenko, Rahman | 2019 | Suboptimality of local algorithms for a class of max-cut problems | 10.1214/18-AOP1291, 1707.05386 | 배경 | OGP | 메타데이터만 |
| Montanari | 2019 | Optimization of the Sherrington-Kirkpatrick Hamiltonian | 10.1109/FOCS.2019.00087, 1812.10897 | 배경 | | 메타데이터만 |
| El Alaoui, Montanari, Sellke | 2021 | Optimization of mean-field spin glasses | 10.1214/21-AOP1519, 2001.00904 | 배경 | Ising 혼합 알고리즘 문턱 | 메타데이터만 |
| Sellke | 2024 | Optimizing mean field spin glasses with external field | 10.1214/23-EJP1066, 2105.03506 | 배경 | | 메타데이터만 |
| Sellke | 2020 | Approximate ground states of hypercube spin glasses are near corners | 2009.09316 | 배경 | | 메타데이터만 |
| Gamarnik, Jagannath | 2021 | The overlap gap property and approximate message passing algorithms for p-spin models | 10.1214/20-AOP1448, 1911.06943 | 배경 | | 메타데이터만 |
| Gamarnik | 2021 | The overlap gap property: a topological barrier to optimizing over random structures | 10.1073/pnas.2108492118, 2109.14409 | 배경 | OGP 개관 | 메타데이터만 |
| Huang, Sellke | 2022 | Tight Lipschitz hardness for optimizing mean field spin glasses | 10.1109/FOCS54457.2022.00037, 2110.07847 | 배경 | | 메타데이터만 |
| Huang, Sellke | 2025 | Strong low degree hardness for stable local optima in spin glasses | 2501.06427 | 배경 | 1절과 같음 | 원문(grep), 기인용(SK) |
| Huang, Sellke | 2023 | A constructive proof of the spherical Parisi formula | 2311.15495 | 배경 | | 기인용(구형) |

## 6. 핵심 선행 후보 원문 확인 (1, 2 갈래)

받은 판: arXiv e-print TeX. 경로는 <scratchpad>/prior_full/dl/ 및 .../scratchpad/lit/.

1. de Oliveira-Fontanari 1997, cond-mat/9708133v1 (land.tex, 932줄)
   - 대상: 순수 Ising p-spin + 외장 h, 1-flip 국소 최적(Δ_i>0 ∀i), 고정 에너지 밀도 ε (식 Y, 234-240행).
   - 고정 에너지 annealed 개수 ⟨N(ε)⟩ 계산(196행), 쌍 개수 ⟨M(q,ε)⟩로 2차 모멘트 계산, "self-averaging" 영역 판정(206-213행, 574-590행).
   - h=0에서 q_t=0 유지 상한: p=2에서 ε=-0.672, p=3에서 ε=-0.792, p=3 이상은 q_t가 불연속 점프(632, 647행). p=2 값은 Roberts의 quenched 복제 계산과 일치한다고 서술(636-645행).
   - 판정: 우리 결과를 포함하지 않음. 혼합 ξ 없음(c=0, c=1 끝점만), BBP·스펙트럼 판정 없음, 3차 결손 없음, 엄밀 아님.
     다만 (c)의 "쌍 개수 겹침 최대점 이동이 전이"라는 구조와 홀수 p 불연속(우리 §29 "p 홀수는 E_t 아래에서 2차 모멘트 실패")은 물리 선례로 인용해야 한다.
   - 주의: 이 문헌의 p=3 값 -0.792는 순수 p=3의 2차 모멘트 전이이며, survey/REPORT.md 표의 (c≈1, p=3) annealed 영점 0.7912와는 다른 양이다(우연한 근접, 대조 미실시).

2. Dandi-Gamarnik-Zdeborová 2023, 2305.03591v2 (CAMSrevision-arxiv.tex)
   - 대상: 2체 상호작용(희소·조밀 그래프, SK형 가우스)의 이등분, h-안정 꼭짓점 n-o(n)개. p-spin·혼합 없음(grep "p-spin", "mixed" 0건).
   - E_cor(h): 겹침 0이 아닌 쌍이 직교 쌍을 압도하는 에너지, 2차 모멘트 실패점(497-502행). E_cor(0)≈-0.672가 Bray-Moore 값과 일치(502행).
   - 판정: c=1의 (c) 일부(2차 모멘트 성공 구간과 실패점 위치)를 이미 담음. 0<c<1, annealed=quenched 증명(정확 1-flip), BBP 판정, 3차 결손은 없음.

3. ADLO 2019, 1712.07775v1 (LocalOptima_arXiv.tex)
   - 정리 1(286-295행): SK에서 P(σ 국소 최적)의 지수 α*-log2, 국소 최적의 에너지가 -v*/2≈-0.506 근방에 집중(α*≈0.199, 297행).
   - 판정: c=1의 (a) 총 개수와 annealed 최대점만. 고정 에너지 곡선 R(x)=x²/4-μ*(x)는 사실상 SK 고정 에너지 annealed 지수의 형태이나 정리는 총 개수와 에너지 집중이다. quenched, 혼합 없음.

4. Belius-Schmidt 2022, 2207.14361v1 (rad_deriv.tex)
   - 구형 혼합, 반지름 미분 고정 국소 최대: 2차 모멘트 ≤ 1차 모멘트 제곱(지수 척도)이 모든 ξ에서 성립(139-141행). 고정 에너지에서는 "only true for ... very special mixed p-spin models"(153행). quenched 일치는 추측(conj, 182-187행).
   - 판정: 구형, Kac-Rice, 다른 제약 변수. 우리 대상과 겹치지 않음. "혼합에서 고정 에너지 2차 모멘트가 깨진다"는 구형 쪽 배경 문장으로 인용 가능.

5. Gamarnik-Jagannath-Kızıldağ 2025, 2307.07461v1 (main-arXiv.tex)
   - 순수 Ising p(큰 p), 집합 S(ε)={H≥(1-ε)√(2ln2)}의 크기에 대해 E|S|²=(E|S|)²(1+o(1))(명제, 458-466행). 혼합 절은 주석 처리(691-692행).
   - 판정: 국소 최적 개수 아님. Ising 큐브 위 2차 모멘트의 방법 선례로만 인용.

6. Crisanti-Leuzzi-Rizzo 2005, cond-mat/0406649 (IsPspin.tex)
   - 순수 Ising p-spin의 TAP 복잡도(양의 온도, T=0.5, 0.25 등). "unlike in the SK model, in the present case the annealed complexity is exact"(967-969행).
   - 판정: TAP·양의 온도·순수 p. 1-flip 0온도와 다름. (e) 홀수 p 1RSB 물리 배경.

7. Huang-Sellke 2025, 2501.06427v2 (main.tex): 안정 국소 최적의 저차 다항 알고리즘 난이도. 개수·에너지 공식 없음(grep "first moment", "annealed" 해당 없음). 배경.

8. Erba-Behrens-Krzakala-Zdeborová 2024, 2405.04267 (article.tex): SK 0온도 동역학의 annealed DMFT, 끝점 에너지. 고정 에너지 안정 상태 개수 아님(300-306행). 배경.

## 7. 기존 조사 대비 바뀌는 점

- survey/REPORT.md 1(a) "물리: de Oliveira-Fontanari(cond-mat/9708133, 순수 p annealed)" → "순수 p annealed와 쌍 개수(2차 모멘트), h=0 전이 p=2 -0.672, p=3 -0.792(점프)"로 고칠 필요. 원본 수정은 이 작업 범위 밖(새 파일만 작성)이라 여기 기록만 한다.
- 선행 판정("Ising 혼합 0<c<1의 고정 에너지 annealed 지수, BBP 판정, E_t, 3차 결손, 쌍 조건 증명은 2026-08-31 이전 문헌에 없음")은 바뀌지 않음.
- 새 인용 필수 후보(현재 SK·구형 원고 미인용): de Oliveira-Fontanari 1997, Gamarnik-Li 2018, Féral-Péché 2007, Maïda 2007, Benaych-Georges-Nadakuditi 2011, BBP 2005, Panchenko 2014, Monasson 1995, Crisanti-Leuzzi-Rizzo 2005, Gardner 1985.

## 8. 확인 못 한 것

- 메타데이터만 확인한 항목의 "연결" 칸 내용은 기억 기반 [추정]. 특히 Cherrier-Dean-Lefèvre 2003, Ben Arous-Dembo-Guionnet 2001, Gross-Mézard 1984, Bray-Moore 1980-81 각 편의 정확한 범위는 본문 미열람.
- Bray-Moore, Tanaka-Edwards, Roberts, Gross-Mézard, Gardner, Kurchan-Parisi-Virasoro 등 arXiv 이전 문헌은 원문 미열람(유료 저널).
- Angelini·Ricci-Tersenghi 계열에서 Ising 국소 최소 개수 논문, Ising 2+p 물리 계산은 검색으로 찾지 못함(부재 증명 아님).
- arXiv API와 OpenAlex 검색은 조회 중 429(한도)로 여러 번 막혔고, 검색어 일부는 Crossref로 대체했다. Semantic Scholar, Google Scholar, MathSciNet은 이번에 쓰지 않음.
- Ledoux 책 연도(2001 원판, OpenAlex는 2005), Tucker 책 DOI 두 개(10.1515/9781400838974, 10.2307/j.ctvcm4g18) 중 정본 미확인.

## 9. BibTeX 후보 (Crossref 변환 또는 arXiv API 메타데이터, 기인용 제외)

Crossref BibTeX 원본: <scratchpad>/prior_full/bib/*.bib. 아래는 그 내용을 그대로 옮기거나(DOI 있는 것),
arXiv API 응답의 제목·저자·연도로 만든 것(arXiv만 있는 것)이다. 키는 새로 붙였다. 내용 필드는 고치지 않았다(Crossref의 HTML 태그가 제목에 남은 경우 그대로).

```bibtex
% Crossref 변환분(HTML 태그만 제거, 중복 키에는 b 접미사)
@article{Knowles_2013, title={The Isotropic Semicircle Law and Deformation of Wigner Matrices}, volume={66}, ISSN={1097-0312}, url={http://dx.doi.org/10.1002/cpa.21450}, DOI={10.1002/cpa.21450}, number={11}, journal={Communications on Pure and Applied Mathematics}, publisher={Wiley}, author={Knowles, Antti and Yin, Jun}, year={2013}, month=Apr, pages={1663–1749} }
@article{Chen_2022, title={Generalized TAP Free Energy}, volume={76}, ISSN={1097-0312}, url={http://dx.doi.org/10.1002/cpa.22040}, DOI={10.1002/cpa.22040}, number={7}, journal={Communications on Pure and Applied Mathematics}, publisher={Wiley}, author={Chen, Wei‐Kuo and Panchenko, Dmitry and Subag, Eliran}, year={2022}, month=Jan, pages={1329–1415} }
@article{Ben_Arous_2023, title={Landscape complexity beyond invariance and the elastic manifold}, volume={77}, ISSN={1097-0312}, url={http://dx.doi.org/10.1002/cpa.22146}, DOI={10.1002/cpa.22146}, number={2}, journal={Communications on Pure and Applied Mathematics}, publisher={Wiley}, author={Ben Arous, Gérard and Bourgade, Paul and McKenna, Benjamin}, year={2023}, month=Sept, pages={1302–1352} }
@article{Gamarnik_2017, title={On the max‐cut of sparse random graphs}, volume={52}, ISSN={1098-2418}, url={http://dx.doi.org/10.1002/rsa.20738}, DOI={10.1002/rsa.20738}, number={2}, journal={Random Structures &amp; Algorithms}, publisher={Wiley}, author={Gamarnik, David and Li, Quan}, year={2017}, month=Nov, pages={219–262} }
@book{Panchenko_2013, title={The Sherrington-Kirkpatrick Model}, ISBN={9781461462897}, ISSN={1439-7382}, url={http://dx.doi.org/10.1007/978-1-4614-6289-7}, DOI={10.1007/978-1-4614-6289-7}, journal={Springer Monographs in Mathematics}, publisher={Springer New York}, author={Panchenko, Dmitry}, year={2013} }
@inbook{Cirel_son_1976, title={Norms of Gaussian sample functions}, ISBN={9783540379669}, ISSN={1617-9692}, url={http://dx.doi.org/10.1007/bfb0077482}, DOI={10.1007/bfb0077482}, booktitle={Proceedings of the Third Japan — USSR Symposium on Probability Theory}, publisher={Springer Berlin Heidelberg}, author={Cirel’son, B. S. and Ibragimov, I. A. and Sudakov, V. N.}, year={1976}, pages={20–41} }
@article{Arous_2001, title={Aging of spherical spin glasses}, volume={120}, ISSN={1432-2064}, url={http://dx.doi.org/10.1007/pl00008774}, DOI={10.1007/pl00008774}, number={1}, journal={Probability Theory and Related Fields}, publisher={Springer Science and Business Media LLC}, author={Arous, G. Ben and Dembo, A. and Guionnet, A.}, year={2001}, month=May, pages={1–67} }
@article{Tucker_2002, title={A Rigorous ODE Solver and Smale’s 14th Problem}, volume={2}, ISSN={1615-3375}, url={http://dx.doi.org/10.1007/s002080010018}, DOI={10.1007/s002080010018}, number={1}, journal={Foundations of Computational Mathematics}, publisher={Springer Science and Business Media LLC}, author={Tucker, Warwick}, year={2002}, month=Jan, pages={53–117} }
@article{F_ral_2007, title={The Largest Eigenvalue of Rank One Deformation of Large Wigner Matrices}, volume={272}, ISSN={1432-0916}, url={http://dx.doi.org/10.1007/s00220-007-0209-3}, DOI={10.1007/s00220-007-0209-3}, number={1}, journal={Communications in Mathematical Physics}, publisher={Springer Science and Business Media LLC}, author={Féral, Delphine and Péché, Sandrine}, year={2007}, month=Mar, pages={185–228} }
@article{Auffinger_2014, title={The Parisi Formula has a Unique Minimizer}, volume={335}, ISSN={1432-0916}, url={http://dx.doi.org/10.1007/s00220-014-2254-z}, DOI={10.1007/s00220-014-2254-z}, number={3}, journal={Communications in Mathematical Physics}, publisher={Springer Science and Business Media LLC}, author={Auffinger, Antonio and Chen, Wei-Kuo}, year={2014}, month=Nov, pages={1429–1444} }
@article{Chen_2020, title={The Generalized TAP Free Energy II}, volume={381}, ISSN={1432-0916}, url={http://dx.doi.org/10.1007/s00220-020-03887-x}, DOI={10.1007/s00220-020-03887-x}, number={1}, journal={Communications in Mathematical Physics}, publisher={Springer Science and Business Media LLC}, author={Chen, Wei-Kuo and Panchenko, Dmitry and Subag, Eliran}, year={2020}, month=Nov, pages={257–291} }
@article{Kivimae_2023, title={The Ground State Energy and Concentration of Complexity in Spherical Bipartite Models}, volume={403}, ISSN={1432-0916}, url={http://dx.doi.org/10.1007/s00220-023-04733-6}, DOI={10.1007/s00220-023-04733-6}, number={1}, journal={Communications in Mathematical Physics}, publisher={Springer Science and Business Media LLC}, author={Kivimae, Pax}, year={2023}, month=Aug, pages={37–81} }
@article{Caffarelli_2000, title={Monotonicity Properties of Optimal Transportation�and the FKG and Related Inequalities}, volume={214}, ISSN={1432-0916}, url={http://dx.doi.org/10.1007/s002200000257}, DOI={10.1007/s002200000257}, number={3}, journal={Communications in Mathematical Physics}, publisher={Springer Science and Business Media LLC}, author={Caffarelli, Luis A.}, year={2000}, month=Nov, pages={547–563} }
@article{P_ch__2005, title={The largest eigenvalue of small rank perturbations of Hermitian random matrices}, volume={134}, ISSN={1432-2064}, url={http://dx.doi.org/10.1007/s00440-005-0466-z}, DOI={10.1007/s00440-005-0466-z}, number={1}, journal={Probability Theory and Related Fields}, publisher={Springer Science and Business Media LLC}, author={Péché, S.}, year={2005}, month=Aug, pages={127–173} }
@article{Gamarnik_2025, title={Shattering in the Ising p-spin glass model}, volume={193}, ISSN={1432-2064}, url={http://dx.doi.org/10.1007/s00440-025-01414-4}, DOI={10.1007/s00440-025-01414-4}, number={1-2}, journal={Probability Theory and Related Fields}, publisher={Springer Science and Business Media LLC}, author={Gamarnik, David and Jagannath, Aukosh and Kızıldağ, Eren C.}, year={2025}, month=Sept, pages={89–141} }
@article{Arous_1997, title={Large deviations for Wigner’s law and Voiculescu’s non-commutative entropy}, volume={108}, ISSN={1432-2064}, url={http://dx.doi.org/10.1007/s004400050119}, DOI={10.1007/s004400050119}, number={4}, journal={Probability Theory and Related Fields}, publisher={Springer Science and Business Media LLC}, author={Arous, G. Ben and Guionnet, A.}, year={1997}, month=Aug, pages={517–542} }
@article{Dean_2000, title={Metastable states of spin glasses on random thin graphs}, volume={15}, ISSN={1434-6028}, url={http://dx.doi.org/10.1007/s100510051151}, DOI={10.1007/s100510051151}, number={3}, journal={The European Physical Journal B}, publisher={Springer Science and Business Media LLC}, author={Dean, D.S.}, year={2000}, month=May, pages={493–498} }
@article{Fyodorov_2013, title={Topology Trivialization and Large Deviations for the Minimum in the Simplest Random Optimization}, volume={154}, ISSN={1572-9613}, url={http://dx.doi.org/10.1007/s10955-013-0838-1}, DOI={10.1007/s10955-013-0838-1}, number={1-2}, journal={Journal of Statistical Physics}, publisher={Springer Science and Business Media LLC}, author={Fyodorov, Yan V. and Le Doussal, Pierre}, year={2013}, month=Sept, pages={466–490} }
@article{Song_2020, title={Local Minima in Disordered Mean-Field Ferromagnets}, volume={180}, ISSN={1572-9613}, url={http://dx.doi.org/10.1007/s10955-019-02480-4}, DOI={10.1007/s10955-019-02480-4}, number={1-6}, journal={Journal of Statistical Physics}, publisher={Springer Science and Business Media LLC}, author={Song, Eric Yilun and Gheissari, Reza and Newman, Charles M. and Stein, Daniel L.}, year={2020}, month=Jan, pages={576–596} }
@article{Belius_2021, title={Triviality of the Geometry of Mixed p-Spin Spherical Hamiltonians with External Field}, volume={186}, ISSN={1572-9613}, url={http://dx.doi.org/10.1007/s10955-021-02855-6}, DOI={10.1007/s10955-021-02855-6}, number={1}, journal={Journal of Statistical Physics}, publisher={Springer Science and Business Media LLC}, author={Belius, David and Černý, Jiří and Nakajima, Shuta and Schmidt, Marius A.}, year={2021}, month=Dec }
@article{Gross_1984, title={The simplest spin glass}, volume={240}, ISSN={0550-3213}, url={http://dx.doi.org/10.1016/0550-3213(84)90237-2}, DOI={10.1016/0550-3213(84)90237-2}, number={4}, journal={Nuclear Physics B}, publisher={Elsevier BV}, author={Gross, D.J. and Mezard, M.}, year={1984}, month=Nov, pages={431–452} }
@article{Gardner_1985, title={Spin glasses with p-spin interactions}, volume={257}, ISSN={0550-3213}, url={http://dx.doi.org/10.1016/0550-3213(85)90374-8}, DOI={10.1016/0550-3213(85)90374-8}, journal={Nuclear Physics B}, publisher={Elsevier BV}, author={Gardner, E.}, year={1985}, month=Jan, pages={747–765} }
@article{Benaych_Georges_2011, title={The eigenvalues and eigenvectors of finite, low rank perturbations of large random matrices}, volume={227}, ISSN={0001-8708}, url={http://dx.doi.org/10.1016/j.aim.2011.02.007}, DOI={10.1016/j.aim.2011.02.007}, number={1}, journal={Advances in Mathematics}, publisher={Elsevier BV}, author={Benaych-Georges, Florent and Nadakuditi, Raj Rao}, year={2011}, month=May, pages={494–521} }
@article{Auffinger_2018, title={On the energy landscape of spherical spin glasses}, volume={330}, ISSN={0001-8708}, url={http://dx.doi.org/10.1016/j.aim.2018.03.028}, DOI={10.1016/j.aim.2018.03.028}, journal={Advances in Mathematics}, publisher={Elsevier BV}, author={Auffinger, Antonio and Chen, Wei-Kuo}, year={2018}, month=May, pages={553–588} }
@article{El_Alaoui_2026, title={Near-optimal shattering in the Ising pure
                    
                      p
                    
                    -spin and rarity of solutions returned by stable algorithms}, volume={192}, ISSN={0304-4149}, url={http://dx.doi.org/10.1016/j.spa.2025.104792}, DOI={10.1016/j.spa.2025.104792}, journal={Stochastic Processes and their Applications}, publisher={Elsevier BV}, author={El Alaoui, Ahmed}, year={2026}, month=Feb, pages={104792} }
@book{Anderson_2009, title={An Introduction to Random Matrices}, ISBN={9781107471580}, url={http://dx.doi.org/10.1017/cbo9780511801334}, DOI={10.1017/cbo9780511801334}, publisher={Cambridge University Press}, author={Anderson, Greg W. and Guionnet, Alice and Zeitouni, Ofer}, year={2009}, month=Nov }
@article{Kurchan_1993, title={Barriers and metastable states as saddle points in the replica approach}, volume={3}, ISSN={1286-4862}, url={http://dx.doi.org/10.1051/jp1:1993217}, DOI={10.1051/jp1:1993217}, number={8}, journal={Journal de Physique I}, publisher={EDP Sciences}, author={Kurchan, J. and Parisi, G. and Virasoro, M. A.}, year={1993}, month=Aug, pages={1819–1838} }
@article{Crisanti_1995, title={Thouless-Anderson-Palmer Approach to the Spherical p-Spin Spin Glass Model}, volume={5}, ISSN={1286-4862}, url={http://dx.doi.org/10.1051/jp1:1995164}, DOI={10.1051/jp1:1995164}, number={7}, journal={Journal de Physique I}, publisher={EDP Sciences}, author={Crisanti, A. and Sommers, H.-J.}, year={1995}, month=July, pages={805–813} }
@article{Franz_1995, title={Recipes for Metastable States in Spin Glasses}, volume={5}, ISSN={1286-4862}, url={http://dx.doi.org/10.1051/jp1:1995201}, DOI={10.1051/jp1:1995201}, number={11}, journal={Journal de Physique I}, publisher={EDP Sciences}, author={Franz, Silvio and Parisi, Giorgio}, year={1995}, month=Nov, pages={1401–1415} }
@article{De_Dominicis_1980, title={White and weighted averages over solutions of Thouless Anderson Palmer equations for the Sherrington Kirkpatrick spin glass}, volume={41}, ISSN={0302-0738}, url={http://dx.doi.org/10.1051/jphys:01980004109092300}, DOI={10.1051/jphys:01980004109092300}, number={9}, journal={Journal de Physique}, publisher={EDP Sciences}, author={De Dominicis, C. and Gabay, M. and Garel, T. and Orland, H.}, year={1980}, pages={923–930} }
@article{Bernaschi_2020, title={Strong ergodicity breaking in aging of mean-field spin glasses}, volume={117}, ISSN={1091-6490}, url={http://dx.doi.org/10.1073/pnas.1910936117}, DOI={10.1073/pnas.1910936117}, number={30}, journal={Proceedings of the National Academy of Sciences}, publisher={National Academy of Sciences}, author={Bernaschi, Massimo and Billoire, Alain and Maiorano, Andrea and Parisi, Giorgio and Ricci-Tersenghi, Federico}, year={2020}, month=July, pages={17522–17527} }
@article{Ben_Arous_2021, title={Counting equilibria of large complex systems by instability index}, volume={118}, ISSN={1091-6490}, url={http://dx.doi.org/10.1073/pnas.2023719118}, DOI={10.1073/pnas.2023719118}, number={34}, journal={Proceedings of the National Academy of Sciences}, publisher={National Academy of Sciences}, author={Ben Arous, Gérard and Fyodorov, Yan V. and Khoruzhenko, Boris A.}, year={2021}, month=Aug }
@article{Gamarnik_2021, title={The overlap gap property: A topological barrier to optimizing over random structures}, volume={118}, ISSN={1091-6490}, url={http://dx.doi.org/10.1073/pnas.2108492118}, DOI={10.1073/pnas.2108492118}, number={41}, journal={Proceedings of the National Academy of Sciences}, publisher={National Academy of Sciences}, author={Gamarnik, David}, year={2021}, month=Oct }
@article{Dean_1994, title={On the metastable states of the zero-temperature SK mode}, volume={27}, ISSN={1361-6447}, url={http://dx.doi.org/10.1088/0305-4470/27/23/006}, DOI={10.1088/0305-4470/27/23/006}, number={23}, journal={Journal of Physics A: Mathematical and General}, publisher={IOP Publishing}, author={Dean, D S}, year={1994}, month=Dec, pages={L899–L905} }
@article{Cavagna_1997, title={An investigation of the hidden structure of states in a mean-field spin-glass model}, volume={30}, ISSN={1361-6447}, url={http://dx.doi.org/10.1088/0305-4470/30/20/009}, DOI={10.1088/0305-4470/30/20/009}, number={20}, journal={Journal of Physics A: Mathematical and General}, publisher={IOP Publishing}, author={Cavagna, Andrea and Giardina, Irene and Parisi, Giorgio}, year={1997}, month=Oct, pages={7021–7038} }
@article{Oliveira_1997, title={Landscape statistics of thep-spin Ising model}, volume={30}, ISSN={1361-6447}, url={http://dx.doi.org/10.1088/0305-4470/30/24/010}, DOI={10.1088/0305-4470/30/24/010}, number={24}, journal={Journal of Physics A: Mathematical and General}, publisher={IOP Publishing}, author={Oliveira, Viviane M de and Fontanari, J F}, year={1997}, month=Dec, pages={8445–8457} }
@article{Oliveira_1999, title={Replica analysis of thep-spin interaction Ising spin-glass model}, volume={32}, ISSN={1361-6447}, url={http://dx.doi.org/10.1088/0305-4470/32/12/004}, DOI={10.1088/0305-4470/32/12/004}, number={12}, journal={Journal of Physics A: Mathematical and General}, publisher={IOP Publishing}, author={Oliveira, Viviane M de and Fontanari, J F}, year={1999}, month=Jan, pages={2285–2296} }
@article{Oliveira_1999b, title={Metastable states in short-ranged
                    p
                    -spin glasses}, volume={32}, ISSN={1361-6447}, url={http://dx.doi.org/10.1088/0305-4470/32/50/302}, DOI={10.1088/0305-4470/32/50/302}, number={50}, journal={Journal of Physics A: Mathematical and General}, publisher={IOP Publishing}, author={Oliveira, Viviane M de and Fontanari, José F and Stadler, Peter F}, year={1999}, month=Dec, pages={8793–8802} }
@article{Cavagna_2003, title={On the formal equivalence of the TAP and thermodynamic methods in the SK model}, volume={36}, ISSN={0305-4470}, url={http://dx.doi.org/10.1088/0305-4470/36/5/301}, DOI={10.1088/0305-4470/36/5/301}, number={5}, journal={Journal of Physics A: Mathematical and General}, publisher={IOP Publishing}, author={Cavagna, Andrea and Giardina, Irene and Parisi, Giorgio and M zard, Marc}, year={2003}, month=Jan, pages={1175–1194} }
@article{Rizzo_2005, title={TAP complexity, the cavity method and supersymmetry}, volume={38}, ISSN={1361-6447}, url={http://dx.doi.org/10.1088/0305-4470/38/15/005}, DOI={10.1088/0305-4470/38/15/005}, number={15}, journal={Journal of Physics A: Mathematical and General}, publisher={IOP Publishing}, author={Rizzo, Tommaso}, year={2005}, month=Mar, pages={3287–3306} }
@article{Erba_2024, title={Quenches in the Sherrington–Kirkpatrick model}, volume={2024}, ISSN={1742-5468}, url={http://dx.doi.org/10.1088/1742-5468/ad685a}, DOI={10.1088/1742-5468/ad685a}, number={8}, journal={Journal of Statistical Mechanics: Theory and Experiment}, publisher={IOP Publishing}, author={Erba, Vittorio and Behrens, Freya and Krzakala, Florent and Zdeborová, Lenka}, year={2024}, month=Aug, pages={083302} }
@article{Behrens_2022, title={(Dis)assortative partitions on random regular graphs}, volume={55}, ISSN={1751-8121}, url={http://dx.doi.org/10.1088/1751-8121/ac8b46}, DOI={10.1088/1751-8121/ac8b46}, number={39}, journal={Journal of Physics A: Mathematical and Theoretical}, publisher={IOP Publishing}, author={Behrens, Freya and Arpino, Gabriel and Kivva, Yaroslav and Zdeborová, Lenka}, year={2022}, month=Sept, pages={395004} }
@article{Ferber_2022, title={Friendly bisections of random graphs}, volume={2}, ISSN={2692-3688}, url={http://dx.doi.org/10.1090/cams/13}, DOI={10.1090/cams/13}, number={10}, journal={Communications of the American Mathematical Society}, publisher={American Mathematical Society (AMS)}, author={Ferber, Asaf and Kwan, Matthew and Narayanan, Bhargav and Sah, Ashwin and Sawhney, Mehtaab}, year={2022}, month=Dec, pages={380–416} }
@article{Jagannath_2018, title={Bounds on the complexity of Replica Symmetry Breaking for spherical spin glasses}, volume={146}, ISSN={0002-9939}, url={http://dx.doi.org/10.1090/proc/13875}, DOI={10.1090/proc/13875}, number={7}, journal={Proceedings of the American Mathematical Society}, publisher={American Mathematical Society (AMS)}, author={Jagannath, Aukosh and Tobasco, Ian}, year={2018}, month=Mar, pages={3127–3142} }
@book{Ledoux_2005, title={The Concentration of Measure Phenomenon}, ISBN={9781470413163}, ISSN={2331-7159}, url={http://dx.doi.org/10.1090/surv/089}, DOI={10.1090/surv/089}, journal={Mathematical Surveys and Monographs}, publisher={American Mathematical Society}, author={Ledoux, Michel}, year={2005}, month=Feb }
@article{Rieger_1992, title={The number of solutions of the Thouless-Anderson-Palmer equations forp-spin-interaction spin glasses}, volume={46}, ISSN={1095-3795}, url={http://dx.doi.org/10.1103/physrevb.46.14655}, DOI={10.1103/physrevb.46.14655}, number={22}, journal={Physical Review B}, publisher={American Physical Society (APS)}, author={Rieger, H.}, year={1992}, month=Dec, pages={14655–14661} }
@article{Crisanti_2003, title={Complexity in the Sherrington-Kirkpatrick model in the annealed approximation}, volume={68}, ISSN={1095-3795}, url={http://dx.doi.org/10.1103/physrevb.68.174401}, DOI={10.1103/physrevb.68.174401}, number={17}, journal={Physical Review B}, publisher={American Physical Society (APS)}, author={Crisanti, A. and Leuzzi, L. and Parisi, G. and Rizzo, T.}, year={2003}, month=Nov }
@article{Crisanti_2004, title={Quenched computation of the dependence of complexity on the free energy in the Sherrington-Kirkpatrick model}, volume={70}, ISSN={1550-235X}, url={http://dx.doi.org/10.1103/physrevb.70.064423}, DOI={10.1103/physrevb.70.064423}, number={6}, journal={Physical Review B}, publisher={American Physical Society (APS)}, author={Crisanti, A. and Leuzzi, L. and Parisi, G. and Rizzo, T.}, year={2004}, month=Aug }
@article{Crisanti_2005, title={Complexity in mean-field spin-glass models: Isingp-spin}, volume={71}, ISSN={1550-235X}, url={http://dx.doi.org/10.1103/physrevb.71.094202}, DOI={10.1103/physrevb.71.094202}, number={9}, journal={Physical Review B}, publisher={American Physical Society (APS)}, author={Crisanti, A. and Leuzzi, L. and Rizzo, T.}, year={2005}, month=Mar }
@article{Eastham_2006, title={Mechanism for the failure of the Edwards hypothesis in the Sherrington-Kirkpatrick spin glass}, volume={74}, ISSN={1550-235X}, url={http://dx.doi.org/10.1103/physrevb.74.020406}, DOI={10.1103/physrevb.74.020406}, number={2}, journal={Physical Review B}, publisher={American Physical Society (APS)}, author={Eastham, P. R. and Blythe, R. A. and Bray, A. J. and Moore, M. A.}, year={2006}, month=July }
@article{Crisanti_2007, title={Amorphous-amorphous transition and the two-step replica symmetry breaking phase}, volume={76}, ISSN={1550-235X}, url={http://dx.doi.org/10.1103/physrevb.76.184417}, DOI={10.1103/physrevb.76.184417}, number={18}, journal={Physical Review B}, publisher={American Physical Society (APS)}, author={Crisanti, Andrea and Leuzzi, Luca}, year={2007}, month=Nov }
@article{Kent_Dobias_2024, title={Conditioning the complexity of random landscapes on marginal optima}, volume={110}, ISSN={2470-0053}, url={http://dx.doi.org/10.1103/physreve.110.064148}, DOI={10.1103/physreve.110.064148}, number={6}, journal={Physical Review E}, publisher={American Physical Society (APS)}, author={Kent-Dobias, Jaron}, year={2024}, month=Dec }
@article{Cherrier_2003, title={Role of the interaction matrix in mean-field spin glass models}, volume={67}, ISSN={1095-3787}, url={http://dx.doi.org/10.1103/physreve.67.046112}, DOI={10.1103/physreve.67.046112}, number={4}, journal={Physical Review E}, publisher={American Physical Society (APS)}, author={Cherrier, R. and Dean, D. S. and Lefèvre, A.}, year={2003}, month=Apr }
@article{Annibale_2003, title={Supersymmetric complexity in the Sherrington-Kirkpatrick model}, volume={68}, ISSN={1095-3787}, url={http://dx.doi.org/10.1103/physreve.68.061103}, DOI={10.1103/physreve.68.061103}, number={6}, journal={Physical Review E}, publisher={American Physical Society (APS)}, author={Annibale, Alessia and Cavagna, Andrea and Giardina, Irene and Parisi, Giorgio}, year={2003}, month=Dec }
@article{Gershenzon_2023, title={On-Site Potential Creates Complexity in Systems with Disordered Coupling}, volume={130}, ISSN={1079-7114}, url={http://dx.doi.org/10.1103/physrevlett.130.237103}, DOI={10.1103/physrevlett.130.237103}, number={23}, journal={Physical Review Letters}, publisher={American Physical Society (APS)}, author={Gershenzon, I. and Lacroix-A-Chez-Toine, B. and Raz, O. and Subag, E. and Zeitouni, O.}, year={2023}, month=June }
@article{Monasson_1995, title={Structural Glass Transition and the Entropy of the Metastable States}, volume={75}, ISSN={1079-7114}, url={http://dx.doi.org/10.1103/physrevlett.75.2847}, DOI={10.1103/physrevlett.75.2847}, number={15}, journal={Physical Review Letters}, publisher={American Physical Society (APS)}, author={Monasson, Rémi}, year={1995}, month=Oct, pages={2847–2850} }
@article{Aspelmeier_2004, title={Complexity of Ising Spin Glasses}, volume={92}, ISSN={1079-7114}, url={http://dx.doi.org/10.1103/physrevlett.92.087203}, DOI={10.1103/physrevlett.92.087203}, number={8}, journal={Physical Review Letters}, publisher={American Physical Society (APS)}, author={Aspelmeier, T. and Bray, A. J. and Moore, M. A.}, year={2004}, month=Feb }
@article{Cavagna_2004, title={Numerical Study of Metastable States in Ising Spin Glasses}, volume={92}, ISSN={1079-7114}, url={http://dx.doi.org/10.1103/physrevlett.92.120603}, DOI={10.1103/physrevlett.92.120603}, number={12}, journal={Physical Review Letters}, publisher={American Physical Society (APS)}, author={Cavagna, Andrea and Giardina, Irene and Parisi, Giorgio}, year={2004}, month=Mar }
@article{Crisanti_2004b, title={Spin-Glass Complexity}, volume={92}, ISSN={1079-7114}, url={http://dx.doi.org/10.1103/physrevlett.92.127203}, DOI={10.1103/physrevlett.92.127203}, number={12}, journal={Physical Review Letters}, publisher={American Physical Society (APS)}, author={Crisanti, A. and Leuzzi, L. and Parisi, G. and Rizzo, T.}, year={2004}, month=Mar }
@article{Fyodorov_2004, title={Complexity of Random Energy Landscapes, Glass Transition, and Absolute Value of the Spectral Determinant of Random Matrices}, volume={92}, ISSN={1079-7114}, url={http://dx.doi.org/10.1103/physrevlett.92.240601}, DOI={10.1103/physrevlett.92.240601}, number={24}, journal={Physical Review Letters}, publisher={American Physical Society (APS)}, author={Fyodorov, Yan V.}, year={2004}, month=June }
@article{Bray_2007, title={Statistics of Critical Points of Gaussian Fields on Large-Dimensional Spaces}, volume={98}, ISSN={1079-7114}, url={http://dx.doi.org/10.1103/physrevlett.98.150201}, DOI={10.1103/physrevlett.98.150201}, number={15}, journal={Physical Review Letters}, publisher={American Physical Society (APS)}, author={Bray, Alan J. and Dean, David S.}, year={2007}, month=Apr }
@article{Kent_Dobias_2021, title={Complex complex landscapes}, volume={3}, ISSN={2643-1564}, url={http://dx.doi.org/10.1103/physrevresearch.3.023064}, DOI={10.1103/physrevresearch.3.023064}, number={2}, journal={Physical Review Research}, publisher={American Physical Society (APS)}, author={Kent-Dobias, Jaron and Kurchan, Jorge}, year={2021}, month=Apr }
@article{Folena_2020, title={Rethinking Mean-Field Glassy Dynamics and Its Relation with the Energy Landscape: The Surprising Case of the Spherical Mixed 
p
-Spin Model}, volume={10}, ISSN={2160-3308}, url={http://dx.doi.org/10.1103/physrevx.10.031045}, DOI={10.1103/physrevx.10.031045}, number={3}, journal={Physical Review X}, publisher={American Physical Society (APS)}, author={Folena, Giampaolo and Franz, Silvio and Ricci-Tersenghi, Federico}, year={2020}, month=Aug }
@article{Ros_2019, title={Complex Energy Landscapes in Spiked-Tensor and Simple Glassy Models: Ruggedness, Arrangements of Local Minima, and Phase Transitions}, volume={9}, ISSN={2160-3308}, url={http://dx.doi.org/10.1103/physrevx.9.011003}, DOI={10.1103/physrevx.9.011003}, number={1}, journal={Physical Review X}, publisher={American Physical Society (APS)}, author={Ros, Valentina and Ben Arous, Gerard and Biroli, Giulio and Cammarota, Chiara}, year={2019}, month=Jan }
@inproceedings{Montanari_2019, title={Optimization of the Sherrington-Kirkpatrick Hamiltonian}, url={http://dx.doi.org/10.1109/focs.2019.00087}, DOI={10.1109/focs.2019.00087}, booktitle={2019 IEEE 60th Annual Symposium on Foundations of Computer Science (FOCS)}, publisher={IEEE}, author={Montanari, Andrea}, year={2019}, month=Nov, pages={1417–1433} }
@inproceedings{Huang_2022, title={Tight Lipschitz Hardness for optimizing Mean Field Spin Glasses}, url={http://dx.doi.org/10.1109/focs54457.2022.00037}, DOI={10.1109/focs54457.2022.00037}, booktitle={2022 IEEE 63rd Annual Symposium on Foundations of Computer Science (FOCS)}, publisher={IEEE}, author={Huang, Brice and Sellke, Mark}, year={2022}, month=Oct, pages={312–322} }
@article{Johansson_2017, title={Arb: Efficient Arbitrary-Precision Midpoint-Radius Interval Arithmetic}, volume={66}, ISSN={0018-9340}, url={http://dx.doi.org/10.1109/tc.2017.2690633}, DOI={10.1109/tc.2017.2690633}, number={8}, journal={IEEE Transactions on Computers}, publisher={Institute of Electrical and Electronics Engineers (IEEE)}, author={Johansson, Fredrik}, year={2017}, month=Aug, pages={1281–1292} }
@article{Achlioptas_2006, title={Random
                    k
                    ‐SAT: Two Moments Suffice to Cross a Sharp Threshold}, volume={36}, ISSN={1095-7111}, url={http://dx.doi.org/10.1137/s0097539703434231}, DOI={10.1137/s0097539703434231}, number={3}, journal={SIAM Journal on Computing}, publisher={Society for Industrial & Applied Mathematics (SIAM)}, author={Achlioptas, Dimitris and Moore, Cristopher}, year={2006}, month=Jan, pages={740–762} }
@article{Montanari_2003, title={On the nature of the low-temperature phase in discontinuous mean-field spin glasses}, volume={33}, ISSN={1434-6036}, url={http://dx.doi.org/10.1140/epjb/e2003-00174-7}, DOI={10.1140/epjb/e2003-00174-7}, number={3}, journal={The European Physical Journal B - Condensed Matter}, publisher={Springer Science and Business Media LLC}, author={Montanari, A. and Ricci-Tersenghi, F.}, year={2003}, month=June, pages={339–346} }
@article{Horner_2007, title={Time dependent local field distribution and metastable states in the SK-spin-glass}, volume={60}, ISSN={1434-6036}, url={http://dx.doi.org/10.1140/epjb/e2008-00017-1}, DOI={10.1140/epjb/e2008-00017-1}, number={4}, journal={The European Physical Journal B}, publisher={Springer Science and Business Media LLC}, author={Horner, H.}, year={2007}, month=Dec, pages={413–422} }
@inbook{Ros_2023, title={The High-dimensional Landscape Paradigm: Spin-Glasses, and Beyond}, ISBN={9789811273926}, url={http://dx.doi.org/10.1142/9789811273926_0006}, DOI={10.1142/9789811273926_0006}, booktitle={Spin Glass Theory and Far Beyond}, publisher={WORLD SCIENTIFIC}, author={Ros, Valentina and Fyodorov, Yan V.}, year={2023}, month=Aug, pages={95–114} }
@article{Parisi_1995, title={On the Number of Metastable States in Spin Glasses}, volume={32}, ISSN={1286-4854}, url={http://dx.doi.org/10.1209/0295-5075/32/1/003}, DOI={10.1209/0295-5075/32/1/003}, number={1}, journal={Europhysics Letters (EPL)}, publisher={Oxford University Press (OUP)}, author={Parisi, G and Potters, M}, year={1995}, month=Oct, pages={13–17} }
@article{Baik_2005, title={Phase transition of the largest eigenvalue for nonnull complex sample covariance matrices}, volume={33}, ISSN={2168-894X}, url={http://dx.doi.org/10.1214/009117905000000233}, DOI={10.1214/009117905000000233}, number={5}, journal={The Annals of Probability}, publisher={Institute of Mathematical Statistics}, author={Baik, Jinho and Ben Arous, Gérard and Péché, Sandrine}, year={2005}, month=Sept, pages={1643–1697} }
@article{Capitaine_2012, title={Central limit theorems for eigenvalues of deformations of Wigner matrices}, volume={48}, ISSN={0246-0203}, url={http://dx.doi.org/10.1214/10-aihp410}, DOI={10.1214/10-aihp410}, number={1}, journal={Annales de l’Institut Henri Poincaré, Probabilités et Statistiques}, publisher={Institute of Mathematical Statistics}, author={Capitaine, M. and Donati-Martin, C. and Féral, D.}, year={2012}, month=Feb, pages={107–133} }
@article{Panchenko_2014, title={The Parisi formula for mixed $p$-spin models}, volume={42}, ISSN={2168-894X}, url={http://dx.doi.org/10.1214/12-aop800}, DOI={10.1214/12-aop800}, number={3}, journal={The Annals of Probability}, publisher={Institute of Mathematical Statistics}, author={Panchenko, Dmitry}, year={2014}, month=May, pages={946–958} }
@article{Dembo_2017, title={Extremal cuts of sparse random graphs}, volume={45}, ISSN={2168-894X}, url={http://dx.doi.org/10.1214/15-aop1084}, DOI={10.1214/15-aop1084}, number={2}, journal={The Annals of Probability}, publisher={Institute of Mathematical Statistics}, author={Dembo, Amir and Montanari, Andrea and Sen, Subhabrata}, year={2017}, month=Mar, pages={1190–1217} }
@article{Chen_2019, title={Suboptimality of local algorithms for a class of max-cut problems}, volume={47}, ISSN={2168-894X}, url={http://dx.doi.org/10.1214/18-aop1291}, DOI={10.1214/18-aop1291}, number={3}, journal={The Annals of Probability}, publisher={Institute of Mathematical Statistics}, author={Chen, Wei-Kuo and Gamarnik, David and Panchenko, Dmitry and Rahman, Mustazee}, year={2019}, month=May, pages={1587–1618} }
@article{Gamarnik_2021b, title={The overlap gap property and approximate message passing algorithms for $p$-spin models}, volume={49}, ISSN={2168-894X}, url={http://dx.doi.org/10.1214/20-aop1448}, DOI={10.1214/20-aop1448}, number={1}, journal={The Annals of Probability}, publisher={Institute of Mathematical Statistics}, author={Gamarnik, David and Jagannath, Aukosh}, year={2021}, month=Jan, pages={180–205} }
@article{El_Alaoui_2021, title={Optimization of mean-field spin glasses}, volume={49}, ISSN={2168-894X}, url={http://dx.doi.org/10.1214/21-aop1519}, DOI={10.1214/21-aop1519}, number={6}, journal={The Annals of Probability}, publisher={Institute of Mathematical Statistics}, author={El Alaoui, Ahmed and Montanari, Andrea and Sellke, Mark}, year={2021}, month=Nov, pages={2922–2960} }
@article{McKenna_2024, title={Complexity of bipartite spherical spin glasses}, volume={60}, ISSN={0246-0203}, url={http://dx.doi.org/10.1214/22-aihp1327}, DOI={10.1214/22-aihp1327}, number={1}, journal={Annales de l’Institut Henri Poincaré, Probabilités et Statistiques}, publisher={Institute of Mathematical Statistics}, author={McKenna, Benjamin}, year={2024}, month=Feb, pages={636–657} }
@article{Sellke_2024, title={Optimizing mean field spin glasses with external field}, volume={29}, ISSN={1083-6489}, url={http://dx.doi.org/10.1214/23-ejp1066}, DOI={10.1214/23-ejp1066}, number={none}, journal={Electronic Journal of Probability}, publisher={Institute of Mathematical Statistics}, author={Sellke, Mark}, year={2024}, month=Jan, pages={1–47} }
@article{Huang_2026, title={Strong topological trivialization of multi-species spherical spin glasses}, volume={54}, ISSN={2168-894X}, url={http://dx.doi.org/10.1214/25-aop1785}, DOI={10.1214/25-aop1785}, number={2}, journal={The Annals of Probability}, publisher={Institute of Mathematical Statistics}, author={Huang, Brice and Sellke, Mark}, year={2026}, month=Mar, pages={1034–1107} }
@article{Maida_2007, title={Large deviations for the largest eigenvalue of rank one deformations of Gaussian ensembles}, volume={12}, ISSN={1083-6489}, url={http://dx.doi.org/10.1214/ejp.v12-438}, DOI={10.1214/ejp.v12-438}, number={none}, journal={Electronic Journal of Probability}, publisher={Institute of Mathematical Statistics}, author={Maida, Mylène}, year={2007}, month=Jan, pages={1131–1150} }
@article{Subag_2024, title={Free energy landscapes in spherical spin glasses}, volume={173}, ISSN={1547-7398}, url={http://dx.doi.org/10.1215/00127094-2023-0033}, DOI={10.1215/00127094-2023-0033}, number={7}, journal={Duke Mathematical Journal}, publisher={Duke University Press}, author={Subag, Eliran}, year={2024}, month=May, pages={1291–1357} }
@book{Tucker_2011, title={Validated Numerics: A Short Introduction to Rigorous Computations}, ISBN={9781400838974}, url={http://dx.doi.org/10.1515/9781400838974}, DOI={10.1515/9781400838974}, publisher={Princeton University Press}, author={Tucker, Warwick}, year={2011}, month=Dec }
@article{Ben_Arous_2022, title={Exponential growth of random determinants beyond invariance}, volume={3}, ISSN={2690-0998}, url={http://dx.doi.org/10.2140/pmp.2022.3.731}, DOI={10.2140/pmp.2022.3.731}, number={4}, journal={Probability and Mathematical Physics}, publisher={Mathematical Sciences Publishers}, author={Ben Arous, Gérard and Bourgade, Paul and McKenna, Benjamin}, year={2022}, month=Dec, pages={731–789} }
@article{Talagrand_2006, title={The Parisi formula}, volume={163}, ISSN={0003-486X}, url={http://dx.doi.org/10.4007/annals.2006.163.221}, DOI={10.4007/annals.2006.163.221}, number={1}, journal={Annals of Mathematics}, publisher={Annals of Mathematics}, author={Talagrand, Michel}, year={2006}, month=Jan, pages={221–263} }

% arXiv 전용(arXiv API 또는 OpenAlex 메타데이터의 제목·저자·연도)
@misc{KentDobias2024bounds, author={Kent-Dobias, Jaron}, title={Algorithm-independent bounds on complex optimization through the statistics of marginal optima}, year={2024}, eprint={2407.02092}, archivePrefix={arXiv}}
@misc{KentDobias2026susy, author={Kent-Dobias, Jaron P.}, title={Stationary point complexity via minimal supersymmetry breaking}, year={2026}, eprint={2606.28298}, archivePrefix={arXiv}}
@misc{Sellke2020corners, author={Sellke, Mark}, title={Approximate Ground States of Hypercube Spin Glasses are Near Corners}, year={2020}, eprint={2009.09316}, archivePrefix={arXiv}}
@misc{AuffingerChenZeng2017, author={Auffinger, Antonio and Chen, Wei-Kuo and Zeng, Qiang}, title={The SK model is infinite step replica symmetry breaking at zero temperature}, year={2017}, eprint={1703.06872}, archivePrefix={arXiv}}
@misc{Boursier2026ld, author={Boursier, Jeanne}, title={Large deviations for the maximum of the generalized TAP free energy}, year={2026}, eprint={2607.29330}, archivePrefix={arXiv}}
@misc{Parisi2006metastable, author={Parisi, Giorgio}, title={Computing the number of metastable states in infinite-range models}, year={2006}, eprint={cond-mat/0602349}, archivePrefix={arXiv}}
@misc{MaillardBenArousBiroli2019, author={Maillard, Antoine and Ben Arous, G{\'e}rard and Biroli, Giulio}, title={Landscape Complexity for the Empirical Risk of Generalized Linear Models}, year={2019}, eprint={1912.02143}, archivePrefix={arXiv}}
@misc{Fyodorov2013fields, author={Fyodorov, Yan V.}, title={High-Dimensional Random Fields and Random Matrix Theory}, year={2013}, eprint={1307.2379}, archivePrefix={arXiv}}
```
