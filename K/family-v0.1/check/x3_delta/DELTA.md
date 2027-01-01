# delta 제거 판정 (33-family 원고, thm:main)

작성 2027-01-01. 대상 원고는 읽기만 했다. 경로 약칭: `S/` = `sections/`, `[E]/` = `(작업 폴더)/32-energy-exponent/sections/`.

## 0. 결론

**delta 는 제거할 수 있다. 본질적으로 쓰이는 곳이 없다.** 정리를
`I_b = {1-p <= eps_*, T(p) > 0, n(p) < 1}` (열린 구간 `(p_b^-, p_b^+)`, `n(p_b^-) = 1`, `T(p_b^+) = 0`), 문턱 `b_* = b_*(a, rho)` 로 다시 쓸 수 있다.

- 새 추정은 필요 없다. 필요한 것은 (i) lem:interval (a),(c),(d) 와 prop:c0 (d) 를 delta = 0 으로 다시 진술하고 증명 두 줄을 바꾸는 것, (ii) c3, c1, parity, assembly, intro 의 문구 교체다. 수정안 전문은 3절, 줄 단위 목록은 6절.
- 근거의 수준 (구분):
  - **직접 읽어 확인**: data.tex 의 lem:expansion 진술, lem:confine 증명 전체, lem:interval 증명 전체, prop:c0 증명 전체. c3.tex 의 lem:c3-data, lem:c3-limit, lem:c3-dual, lem:c3-duallim, lem:c3-U12, lem:c3-M, lem:c3-contact, lem:c3-WC2 (Step A, A', B, C), lem:c3-U0. 이들은 모두 가정이 `n <= 1` (또는 n 에 대한 가정 없음) 이고 상수가 (a, rho) 에만 의존한다.
  - **검색으로만 확인**: c1.tex, parity.tex 에는 n 이 수식으로 등장하지 않는다 (`I_b`, lem:confine, lem:c3-data 를 통해서만 들어온다). c2.tex 의 prop:c2 는 이미 `n < 1`, `bar b(a, rho)` 로 진술되어 있다 (S/c2.tex:756-765, 790). c2 의 증명 본문은 다시 검증하지 않았다.
  - **수치 확인**: 4개 (a, rho) x 3개 b x 9개 n (4절). n = 0.9 ~ 1 에서 여유가 n 에 따라 줄지 않는다.
  - 즉 "수정안은 전부 썼고, 내가 읽은 범위에서 delta 가 숨어 있는 단계는 없다" 가 정확한 표현이다. c2 본문과 c1, parity 본문의 줄 단위 재검증은 하지 않았다.
- n = 1 끝점: (C1), (C2), (C3) 과 sigma_tau < 0, b_0 > 0, T > 0 은 그대로 성립한다 (수치, 그리고 증명의 가정이 n <= 1 이므로). 깨지는 것은 [E] Prop 4.1 의 전제 `m < 1/sqrt B` (등호가 됨) 하나다. 5.1절.
- n > 1: (C3) 이 즉시 깨진다. 어떤 k_1 < p < k_2 를 골라도 `U_0 - T >= (n-1)^2 w/(w+4) (1+o(1)) > 0`. 원인은 Theta_B 의 가지. 5.2절.

## 1. delta 가 쓰이는 곳 전부 (파일:줄) 과 판정

| 위치 | 내용 | 판정 |
|---|---|---|
| S/intro.tex:37, 39, 42, 46 | thm:main 진술, `n <= 1-delta`, `b_*(a,rho,delta)`, 상수 | 진술만. 교체 |
| S/intro.tex:56, 60 | 끝점 설명 `n = 1-delta`, `R = (1-delta) t_a sqrt(rho b)` | 문구 |
| S/intro.tex:95 | Limitations 4 | 삭제 또는 교체 |
| S/intro.tex:114 | "Constants depend only on (a,rho,delta)" | 문구 |
| S/abstract.tex:2 | "threshold that depends on (a,rho,delta)" | 문구 |
| S/data.tex:339-344 | lem:interval: `b_4(a,rho,delta)`, `J_b`, `eps_delta` | **유일한 실제 사용처**. 편의 (아래) |
| S/data.tex:381-385 | lem:interval (a) 증명: 왼쪽 끝 `n^2 < (1-delta)^2`, 오른쪽 끝 `T(eps_delta) > 0` | 편의. delta = 0 에서 그대로 됨 |
| S/data.tex:389, 393-395 | (c), (d) 증명의 `eps_delta`, `R_delta` | 기호 교체 |
| S/data.tex:397 | "b_4 stays bounded as delta -> 0" | 원고 스스로 편의임을 인정 |
| S/data.tex:425, 455 | prop:c0 (d): `n <= 1-delta < 1` | `n < 1` 로 충분 (prop:c0 (c) 의 가정이 n < 1, S/data.tex:421) |
| S/c2.tex:765, 790 | prop:c2 는 "for every delta", lem:c2G 는 n = 1 까지 고름 | 이미 delta 없음 |
| S/c3.tex:2, 34 | 절 머리 "delta > 0 fixed", "C depend on (a,rho,delta)" | 문구. 증명 안에서 delta 를 쓰는 줄 없음 |
| S/c3.tex:492 | lem:c3-U12: "n <= 1-delta holds on I_b" | lem:c3-dual 의 가정은 `n <= 1` (S/c3.tex:407) |
| S/c3.tex:676 | lem:c3-U0: "n <= 1-delta" | lem:c3-M 의 가정은 `n <= 1` (S/c3.tex:514) |
| S/c3.tex:681 | prop:c3 진술 | 문구 |
| S/c3.tex:697 | Remark (d): "enters only through n<1 and Lemmas expansion, confine" | 원고 스스로 인정. 내가 읽은 결과와 일치 |
| S/c1.tex:223 | prop:c1 진술 "delta > 0" | 문구. Lone 은 z, z' 의 자료 (h, lambda) 만의 함수라 n 이 안 들어감 (S/c1.tex:252 "uses only that eps is small and R is large") |
| S/parity.tex:354, 376 | prop:par-c1 진술, Remark | 문구. 같은 이유 |
| S/assembly.tex:32 (표), 54, 57, 59, 61, 63, 65, 69 | 상수, J_b, Step 1, Step 3 | 문구와 기호 |
| NOTATION.md:11, 14, 17 | 규약 | 문구 |

(c2.tex:463, 483 의 `\delta` 는 벡터 이름이고, c1.tex:212 는 라벨 `eq:c1-delta` 다. 관계없음.)

## 2. n -> 1 에서 각 양의 거동 (퇴화하는 것이 있는가)

아래에서 `x = 1 - n`. 점근식은 원고의 전개 (lem:expansion, S/data.tex:168-196, "No assumption is made on n") 에서 n = 1 을 넣은 것이고, 수치는 `out_d2.txt` (b = 160 ~ 1e8).

| 양 | n -> 1 극한 | 퇴화? | 근거 |
|---|---|---|---|
| `R_1 = b eps` (n = 1) | `t_a sqrt(rho b) (1 + O(1/sqrt b))` | 아니오, 무한대로 | (A-n) S/data.tex:181. 수치 비 1.0015 (b=1e6), 1.0001 (1e8) |
| `T` | `(1/2) log R_1 - 1 - w/4 + O(1/R_1)`, 양수 | 아니오 | (A-Tcor) S/data.tex:193, `C(1) = -1`. `R_0(1) = e^{2+w/2} <= e^{2.5}`. 수치 (T - T_inf) R = 1.66 ~ 2.21 (b >= 1e6, 6개 (a,rho)) |
| `b_0` | `b_a + O(eps)` > 0 | 아니오 | (A-ut). n 무관 |
| `t^2 v` | `w + O(eps + b e^{-R})` < 1 | 아니오 | (A-v). n 무관 |
| `eps sigma_tau` | `-rho t_a + O(eps + R e^{-R})` | 아니오 | prop:c0 (b), "uniform in n" (S/data.tex:419). 수치 -0.42143 대 -0.42130 |
| `eps T_eps`, `t_a E_eps` | `1/2 + O(.)`, `-1/2 + O(.)` | 아니오 (단조성 유지) | (A-Teps), (A-Eeps) 에 n = 1. 수치 0.4979, -0.4986 (b=1e6) |
| `Sigma(E,y) - T` | `(1/2) log(1/eps) + c_S + O(1/R)` >= `(1/4) log b - C` | 아니오 | prop:c0 (c). n^2/2 와 1/(2n^2) 이 정확히 상쇄. 수치 잔차 0.0035 (b=1e6) |
| (C1) 의 Subag 여유 | n 무관 | 아니오 | Lone 에 tau 의 자료가 없다. 수치 max Lone/q^2 가 n = 0.9 ~ 1.05 에서 같은 값 |
| (C2) 여유 | c -> 0: `-(1-w)/2`. c -> 1: `-omega(n) - T`, `omega(1) = 0`, `omega >= 0` (n <= 1) | 아니오 | `omega'(n) = -(1-n^2)^2/(2n^3) <= 0`. c -> 1 여유는 -T(n=1) 로 오히려 큼 |
| (C3) 여유 | `psi(kappa) + O(1/R)`, 극한 함수와 헤시안 `H_0 = diag(1/2, 2/(nu^2 v_a))` 가 n 무관 | 아니오 | (c3-Pi0) S/c3.tex:616-618. n 은 `n^2 in [0,1]`, `eps/n`, `eps n^{-2}` 로만 들어옴 (S/c3.tex:262, 612) |
| **tau 의 헤시안 가장자리** `y - 2 sqrt B` | `sqrt B (1-n)^2/n -> 0` | **예** (이차로 0) | `y = sqrt B (n + 1/n)` |
| **[E] Prop 4.1 의 전제** `m < 1/sqrt B` | 등호 | **n = 1 에서만 깨짐** | [E]/criterion.tex:2 |

퇴화하는 것은 tau 에서의 헤시안 간격 하나뿐이다. 이것은 (C0)~(C3) 의 부등식 어디에도 여유로 들어가지 않는다. 들어가는 곳은 [E] Prop 4.1 의 하계 증명이다 ([E]/criterion.tex:51, "spectra below a negative constant because y > 2 sqrt B", 그리고 kappa 를 고르는 49행). 그 증명은 p 를 고정하고 하므로 n < 1 인 각 p 에서 그대로 적용된다. 다만 그 증명 안의 상수 (kappa, eta_0, 수렴 속도) 는 n -> 1 에서 고르지 않다. thm:main (c) 는 원래 "for fixed p; we claim no uniformity" (S/intro.tex:100) 이므로 진술은 영향받지 않는다.

왜 (C3) 이 n = 1 까지 고른가 (읽어서 확인한 핵심 두 줄):
1. 상계 `M` 과 쌍대 한계는 `Theta_B(y') <= y'^2/(4B) + J(y) + J'(y)(y'-y)` 를 쓴다 (S/c3.tex:413-416). `J` 는 R 전체에서 오목이고 C^1 이라 이 접선 부등식은 `y >= 2 sqrt B` 인 모든 y, 즉 n <= 1 전부에서 성립한다. Theta_B 의 이차 미분 (n -> 1 에서 `-(1/2)(Y-2)^{-1/2}` 로 발산) 은 쓰이지 않는다.
2. 접점 조건은 `Theta_B'(y) = m` 뿐이고 (S/c3.tex:413, 538) 이것은 n <= 1 과 동치다.

## 3. 수정안 (전문)

기호: `eps_1(b)` 는 `D_b` 위에서 `n(eps_1) = 1` 인 점, `R_1 = b eps_1`, `J_b^0 = {eps <= eps_3 : T >= 0, n <= 1}`.

### 3.1 lem:interval 의 뒷부분 (S/data.tex:339-344 대체)

> Moreover there is `b_4 = b_4(a, rho) >= b_3` such that for `b >= b_4`:
> (a) the set `J_b^0 = {eps <= eps_3 : T >= 0, n <= 1}` is a nonempty closed interval `[eps_T(b), eps_1(b)]` in `D_b` with `T(eps_T) = 0`, `n(eps_1) = 1` and `T(eps_1) > 0`;
> (b) on `J_b^0` the function T is strictly increasing and E is strictly decreasing in eps. With `p_b^- = 1 - eps_1`, `p_b^+ = 1 - eps_T`, the set `{p : 1-p <= eps_3, T(p) > 0, n(p) < 1}` is the open interval `(p_b^-, p_b^+)`, and on `[p_b^-, p_b^+]` E is strictly increasing and T strictly decreasing in p;
> (c) `eps_1(b) <= 1.15 sqrt(rho) t_max / sqrt b`; hence for `eps' in (0, eps_3]` and `b >= max(b_4, (1.15 sqrt(rho) t_max/eps')^2)` the set `J_b^0` does not change if eps_3 is replaced by eps';
> (d) `E(eps_T) - E(eps_1) = sqrt(rho log b/(2b)) (1 + O(1/sqrt(log b)))`; moreover `R_1 = t_a sqrt(rho b) (1 + O(b^{-1/2}))`.

증명 (S/data.tex:381-395 에서 바뀌는 줄만. 나머지는 그대로):

(a) lem:confine (a) 에 의해 `{eps <= eps_3 : T >= 0, n <= 1}` 은 `{R >= R_low(b)}`, 따라서 `D_b` 에 들어 있다 (이 줄은 원문 그대로, 원문도 이미 `n <= 1` 로 쓴다, S/data.tex:381). `D_b` 는 구간이고 그 위에서 n 은 순증가 (A-neps). 왼쪽 끝 `R = 3 log b` 에서 (A-n) 으로 `n^2 <= C (log b)^2/b < 1`, 오른쪽 끝에서 `n^2 >= c eps_3^2 b > 1`. 그러므로 `D_b ∩ {n <= 1} = [3 log b/b, eps_1]`, `n(eps_1) = 1`. 이 구간 위에서 `eps T_eps >= 1/(4 n^2) > 0` (원문 S/data.tex:339, 가정이 n <= 1) 이라 T 는 순증가. 왼쪽 끝에서 `T < 0` (원문 그대로: n <= 1 이고 `R = 3 log b < R_low(b)` 이면 lem:confine (a) 의 대우). 오른쪽 끝: (A-n) 에 n = 1 을 넣으면 `R_1^2 = b R_1 eps_1 = rho t_a^2 b (1 + O(eps_1 + e^{-R_1} + 1/b))`, 그리고 `eps_1 <= C/sqrt b` (lem:confine (b) 의 Step 8 은 n <= 1 만 쓴다, S/data.tex:303) 이므로 `R_1 = t_a sqrt(rho b)(1 + O(b^{-1/2}))`. (A-Tcor) (가정 n <= 1, S/data.tex:191-194) 와 `R_0(1) = e^{2 + w/2}` 로
`T(eps_1) = (1/2) log(R_1/R_0(1)) + O(1/R_1) + O(R_1 e^{-R_1})`,
이것은 `R_1 > e^{2+w/2} e^{2C/R_1}` 이면 양수이고, 그 조건은 `b >= b_4(a, rho)` 에서 성립한다. 따라서 `{T >= 0} ∩ [3 log b/b, eps_1] = [eps_T, eps_1]`.

(b) (a) 와 단조성. `{T > 0, n < 1}` 은 `(eps_T, eps_1)` 이다: T 가 순증가라 `eps > eps_T` 에서 T > 0, n 이 순증가라 `eps < eps_1` 에서 n < 1.

(c) lem:confine (b) 를 점 `eps_1 in J_b^0` 에 적용 (가정 `n <= 1`, `T >= 0` 이 성립).

(d) 원문 그대로, `R_delta` 대신 `R_1`: `1/R_1`, `eps_1`, `eps_T` 가 `O(b^{-1/2})` 이라는 것만 쓰인다.

delta 가 있던 원래 진술은 따름정리로 남는다: `{n <= 1 - delta}` 는 `J_b^0` 의 부분 구간이다.

### 3.2 prop:c0 (d) (S/data.tex:425-429, 455 대체)

> (d) Let `b >= max(b_4, b_5)`. For every p with `1-p in J_b^0`, `T(p) > 0` and `n(p) < 1`, the standing assumptions `m < 1/sqrt B`, `t < 1/sqrt v`, `b_0 > 0` and (C0) hold, and `Sigma(E(p)) - T(p) >= (1/4) log b - C > 0`.

증명에서 바뀌는 줄: "On `J_b` we have `n <= 1-delta < 1`" 을 "By assumption `n < 1`; on `J_b^0`, `R >= R_low(b) > 3 log b` and `eps <= C/sqrt b <= eps_4`" 로. 나머지 (prop:c0 (b) 는 n 에 고르고, (c) 는 n < 1 만 가정, lem:confine (b),(d) 는 n <= 1 에서 `R e^{-R}/n^2 <= C R^{-2}`) 는 그대로다.

### 3.3 prop:c3, prop:c1, prop:par-c1

진술에서 "and delta > 0" 을 지우고 `I_b` 를 새 정의로 읽는다. 증명은 한 글자도 바꿀 필요가 없고, 두 군데의 정당화 문구만 바꾼다:
- S/c3.tex:492 "`n <= 1-delta` holds on `I_b`" -> "`n < 1` on `I_b`".
- S/c3.tex:676 "`n <= 1-delta`" -> "`n < 1`".
근거: lem:c3-data 는 lem:confine (가정 n <= 1, T >= 0) 과 lem:expansion (n 가정 없음) 만 쓴다 (S/c3.tex:62-64). lem:c3-limit 의 압축 집합은 `0 <= n^2 <= 1` 로 닫혀 있다 (S/c3.tex:230). lem:c3-dual, lem:c3-M 의 가정은 `n <= 1`. lem:c3-contact 는 `Theta_B'(y) = m` 과 [E] Prop 3.2 (전제 m < 1/sqrt B, 즉 n < 1) 를 쓴다. lem:c3-WC2 의 Step A' 은 `eps/n <= C/R`, `eps n^{-2} <= C/R` (n 의 아래쪽 한계) 만 쓴다 (S/c3.tex:611-612).

c1, parity: n 이 나오지 않는다. `p in I_b` 는 lem:c3-data (a),(b),(i) 를 부르는 데만 쓰인다.

### 3.4 thm:main (S/intro.tex:36-54 대체안)

> Let `a >= 3`, `0 < rho < 1`. There are `eps_* = eps_*(a, rho)` and `b_* = b_*(a, rho)` such that for every integer `b >= b_*` with a, b not both odd, with
> `I_b = {p in (0,1) : 1-p <= eps_*, T(p) > 0, n(p) < 1}`:
> (a) `I_b` is a nonempty open interval `(p_b^-, p_b^+)` with `n(p_b^-) = 1` and `T(p_b^+) = 0`. On `[p_b^-, p_b^+]` E is strictly increasing and T strictly decreasing, and (main-R) holds with constants depending only on (a, rho).
> (b), (c): unchanged.

설명문 (S/intro.tex:56, 60): "for every energy in the open interval `(E(p_b^-), E(p_b^+))`", "The lower end is the energy at which n = 1, the threshold energy of [KDK]; it is not included", "at the end n = 1 we have `R = t_a sqrt(rho b)(1+o(1))`".

(c) 에 덧붙일 한 문장 (권장): "The convergence is for fixed p. The proof of Proposition 4.1 of [E] uses that the Hessian at tau has a spectral gap, which is `y - 2 sqrt B = sqrt B (1-n)^2/n` here, so no uniformity as `n -> 1` is claimed."

### 3.5 assembly (S/assembly.tex:54-69)

- 54행: "Proposition c2 holds ... n(p) < 1" 은 그대로. 그 뒤 "Sections c3 and c1 let their constants depend on (a,rho,delta) and do not record ..." 두 문장을 지우고 "`eps^{(1)}, eps^{(3)}, eps^{(1')}, b^{(1)}, b^{(3)}, b^{(1')}` depend only on (a, rho)" 로.
- 57행: `b_4(a, rho, delta)` -> `b_4(a, rho)`. 59행: "`b_*` depends only on (a, rho)".
- 61-65행 (Step 1): `J_b` -> `J_b^0 = [eps_T, eps_1]`, `I_b = {p : 1-p in J_b^0, T(p) > 0, n(p) < 1} = (p_b^-, p_b^+)`, `p_b^- = 1 - eps_1`. 비어 있지 않음은 `eps_T < eps_1` (T(eps_1) > 0).
- 69행 (Step 3): "`m < 1/sqrt B` is `n < 1`, which holds by the definition of `I_b`".
- 32행 (표): "`n <= 1-delta`" -> "`n < 1`".

## 4. 수치 (조건 (C0)~(C3), [E] 의 정의로)

구현: 자료, 지수 (2.1), Lone, Ltwo, sigma_tau, (C3) 의 상자 최대화는 **다른 심사자의 독립 구현 `33-family/m4_num/core.py`, `c3.py` 를 import 해서 썼다** (읽기만, 수정 없음). 내가 새로 쓴 것: n 의 양쪽 (1 포함) 에서 점 찾기, 항등식 잔차, n > 1 의 가능 점 하계, n > 1 극한 예측 (`d1_nscan.py`). 격자 계산이고 구간 연산이 아니다.

조합: (a, rho) = (3, 0.5), (4, 0.6), (5, 0.2), (8, 0.8). b = 2560, 40960, 1e6. n = 0.9, 0.99, 0.999, 0.9999, 1, 1.0001, 1.001, 1.01, 1.05. 108점. 전체 출력은 `out_d1_<a>_<rho>_<b>.txt` (열 설명은 각 파일 둘째 줄).

요약 (b = 1e6, 나머지 b 도 같은 양상, 파일 참조). `U0` 열은 kappa 격자 `{-kappa_a, -kappa_a/2, -kappa_a/8, 1/40, 1/10, 1/5}` 에서 `(sup - T)/kappa^2` 의 최댓값.

| (a,rho) | n | R | T | eps sigma_tau | max Lone/q^2 | Ltwo(c->1) | U1-T | U2-T | U0(k=p)-T | max (U0-T)/kappa^2 |
|---|---|---|---|---|---|---|---|---|---|---|
| (3,0.5) | 0.99 | 590.7 | 2.0168 | -0.42143 | -0.003372 | -2.0168 | -0.003369 | -0.03106 | 0 (1e-313) | -0.0808 |
| | 0.9999 | 596.6 | 2.0218 | -0.42143 | -0.003372 | -2.0218 | -0.003369 | -0.03006 | 0 (3e-317) | -0.0808 |
| | 1 | 596.7 | 2.0219 | -0.42143 | -0.003372 | -2.0219 | -0.003369 | -0.03005 | 0 (7e-316) | -0.0808 |
| | 1.0001 | 596.8 | 2.0219 | -0.42143 | -0.003372 | -2.0219 | -0.003369 | -0.03004 | **+1.51e-9** | -0.0808 |
| | 1.01 | 602.7 | 2.0267 | -0.42143 | -0.003372 | -2.0267 | -0.003345 | -0.02902 | **+1.45e-5** | -0.0802 |
| | 1.05 | 626.6 | 2.0439 | -0.42143 | -0.003372 | -2.0438 | -0.002786 | -0.02477 | **+3.13e-4** | **+0.67** |
| (4,0.6) | 0.9999 | 542.3 | 2.0051 | -0.41967 | -0.01286 | -2.0051 | -0.01126 | -0.03588 | 0 | -0.180 |
| | 1 | 542.4 | 2.0052 | -0.41967 | -0.01286 | -2.0052 | -0.01126 | -0.03587 | 0 | -0.185 |
| | 1.001 | 542.9 | 2.0057 | -0.41967 | -0.01286 | -2.0057 | -0.01126 | -0.03576 | **+1.27e-7** | -0.185 |
| (5,0.2) | 0.9999 | 180.0 | 1.4788 | -0.080286 | -0.02481 | -1.4788 | -0.01752 | -0.03918 | 0 | -0.280 |
| | 1 | 180.0 | 1.4789 | -0.080286 | -0.02481 | -1.4789 | -0.01752 | -0.03917 | 0 | -0.286 |
| | 1.001 | 180.2 | 1.4794 | -0.080286 | -0.02481 | -1.4794 | -0.01752 | -0.03905 | **+1.14e-7** | -0.286 |
| (8,0.8) | 0.9999 | 484.2 | 1.9929 | -0.43272 | -0.06234 | -1.9929 | -0.03007 | -0.04449 | 0 | -0.481 |
| | 1 | 484.2 | 1.9930 | -0.43272 | -0.06234 | -1.9930 | -0.03007 | -0.04447 | 0 | -0.481 |
| | 1.001 | 484.7 | 1.9935 | -0.43272 | -0.06234 | -1.9935 | -0.03010 | -0.04434 | **+9.21e-8** | -0.482 |

읽는 법과 관찰:
- n <= 1 인 60점 (5개 n x 12 조합) 전부에서 (C1), (C2), (C3) 과 sigma_tau < 0, t^2 v < 1, b_0 > 0, T > 0 이 성립. 가장 작은 b 인 (5, 0.2, 2560) (R = 9.65, T = 0.204) 포함.
- 여유는 n = 0.9 에서 1 로 가도 줄지 않는다. U1 - T 는 `psi(-kappa_a)` 근처 그대로, max Lone/q^2 는 n 과 무관, Ltwo 는 c -> 0 에서 `-(1-w)/2` (파일의 `maxL2/c^2` 열), c -> 1 에서 `-omega(n) - T`.
- "max (U0-T)/kappa^2" 가 n = 1 에서 조금 달라지는 조합이 있다 (예 (4,0.6): -0.180 -> -0.185). 격자 6점의 최댓값이 놓인 kappa 가 같으므로 (`@-0.25`) 값 자체의 변화이고, 방향은 더 음수 쪽이다. 원인은 조사하지 않았다 (n = 1 에서 Theta_B 의 가지가 바뀌는 수치 효과일 수 있음, 미확인).
- 항등식 `c(h,lambda) = 0`, `T(E,y,p,h,sqrt p lambda,0) = T` 의 잔차: n <= 1 에서 1e-56 ~ 1e-565 (자릿수 한계). n = 1 에서도 성립 (C^1 이므로).
- 스크립트의 판정 열에서 n = 1 행의 `C0=N` 또는 `C0=Y` 는 `n < 1` 의 엄격 부등식이 반올림 (n = 1 +- 1e-70 이하) 에 따라 갈린 것이다. 의미 없음.

끝점 자료 (`out_d2.txt`, b = 160 ~ 1e8, 6개 (a, rho)): `R_1/(t_a sqrt(rho b))` -> 1, `T(n=1) > 0` (예외: (3, 0.05, 160) 에서 T(n=1) = -3.9e-5, 즉 그 b 에서 `{T > 0, n < 1}` 이 가까운 가지에서 비어 있음. b_4 가 실제 내용이 있다는 뜻), `eps T_eps` -> 1/2, `t_a E_eps` -> -1/2.

## 5. 끝점과 그 아래 (정찰)

### 5.1 n = 1 (문턱 에너지 자체)

- 부등식 (C1), (C2), (C3), sigma_tau < 0 은 n = 1 에서도 성립한다 (4절 수치. 증명도 가정이 n <= 1 이라 그대로 덮는다. 단 [E] Prop 3.2, 3.3 의 항등식은 전제가 m < 1/sqrt B 라서 n = 1 에서는 양변의 연속성으로 넘겨야 한다).
- 깨지는 것: [E] Prop 4.1 의 전제 `m < 1/sqrt B`. 하계 증명은 tau 의 헤시안이 `-kappa` 이하인 임계점만 세는데 ([E]/criterion.tex:49-51), n = 1 에서는 `y = 2 sqrt B` 라 그런 kappa > 0 가 없다.
- **추정 (증명 아님, [E] 증명의 구조를 읽은 것에 근거)**: 그래도 n = 1 의 에너지 `E_1 = E(p_b^-)` 에서 같은 결론 `N_eta(E_1) = e^{N(T(p_b^-) + o(1))}` 을 얻을 수 있어 보인다.
  - 하계: `|E(p') - E_1| + eta' < eta` 인 `p' in I_b` 를 잡으면 `N_eta(E_1) >= N_{eta'}(E(p'))`, T 는 연속.
  - 상계: [E] 의 상계 증명 ([E]/criterion.tex:38-46) 은 (C3) 과 lem:hstar (z 쪽, `t < 1/sqrt v`, `b_0 > 0`) 만 쓰고 `y > 2 sqrt B` 를 쓰지 않는다. (C3) 은 n = 1 에서 성립.
  - 이것을 원고에 넣으려면 [E] 에서 상계 절반을 별도 명제로 떼어 진술해야 한다. 지금 [E] Prop 4.1 의 진술만으로는 인용할 수 없다. "local maxima" 판은 하계 쪽이 p' 의 극대점을 주므로 같이 따라온다.

### 5.2 n > 1 (문턱 에너지 아래)

깨지는 순서와 크기 (`x = n - 1 > 0`):

1. **가지.** `y = sqrt B (n + 1/n) > 2 sqrt B` 는 여전하지만 `Theta_B'(y) = min(m, 1/(Bm)) = 1/(Bm) != m`. [E] 의 T 는 `Theta_B(y) = n^2/2 - log m` (S/data.tex:444) 을 넣은 값이므로
   `T(E, y, p, h, sqrt p lambda, 0) - T = -omt(n)`, `omt(n) = n^2/2 - 1/(2n^2) - 2 log n = (4/3) x^3 + O(x^4)`.
   이것은 정확한 식이다 (대수 부분 Q 는 n 과 무관하게 성립, S/assembly.tex:40). 수치: n = 1.0001, 1.001, 1.01, 1.05 에서 -1.33e-12, -1.33e-9, -1.31e-6, -1.55e-4, 12개 조합 전부에서 예측과 표시 자리까지 일치.
2. **정류성.** `sqrt B d/dy' T(E, y', p, ...)` 가 기준점에서 `1/n - n = -2x + ...` (0 이 아님). 수치 -0.0002, -0.002, -0.0199, -0.0976. 즉 (Z-ident) 의 `d_y T = 0` 이 깨진다.
3. **(C3) 실패, k_1, k_2 와 무관.** U_0 는 k = p 를 포함한다. 가능한 점 `(y', h, sqrt p lambda)` (`c(h, lambda) = 0` 은 n 과 무관하게 성립) 에서 y' 만 줄이면 지수가 T 를 넘는다. b -> 무한대 극한에서 (lem:c3-limit 의 `Phi_0^{(n)}` 에 `kappa = eta = varrho = 0`, `sigma = dY/n` 을 넣고 참 Theta_1 을 쓰면)
   `g(Y) = Theta_1(Y) - Theta_1(Y_n) - Y_n (Y - Y_n) - (Y - Y_n)^2/2 - w (1/2 - (Y - Y_n)/(n w))^2 + w/4`.
   `Y < 2` (반원 안쪽) 에서 `g'(Y) = -Y/2 + 1/n - 2 (Y - Y_n)/(n^2 w)`, 영점 `Y* = (1/n + 2 Y_n/(n^2 w))/(1/2 + 2/(n^2 w)) = 2 - 2 x w/(w+4) + O(x^2)`. 따라서
   `U_0 - T >= g(Y*) - omt(n) = x^2 w/(w+4) + O(x^3)`.
   (eta = 0 이 제약 `c >= 0` 의 활성 면이라는 것: eta 에 대한 무제약 최적점은 `dY/(n t_a) + eta = v_a t_a/2 > 0` 인데 dY <= 0 이라 eta > 0 이 되어 불가능. 그래서 등호가 아니라 최댓값이라고 예상하지만, 내가 주장하는 것은 하계뿐이다.)
   수치: U_0(k=p) - T (KKT 풀이) 와 가능 점 하계가 일치하고, 예측과도 일치. a = 3 (w/(w+4) = 0.1507): 1.51e-9, 1.50e-7, 1.45e-5, 3.13e-4 (예측 1.51e-9, 1.50e-7, 1.45e-5, 3.12e-4), b = 2560 에서도 같은 값. a = 8: 9.27e-10 (예측 9.26e-10).
   유한 b 에서의 엄밀한 부등식 증명은 쓰지 않았다 (극한식 + 수치).
4. **깨지지 않는 것.** sigma_tau < 0, t^2 v < 1, b_0 > 0, (C1) (n 무관), 그리고 수치상 (C2) 도 n = 1.05 까지 음수 (Ltwo 는 실제 쌍 지수 기준으로 정의되어 접점 항등식이 대수적으로 유지, S/assembly.tex:44).
5. **해석 (추정).** 최적 y' 이 `2 sqrt B` 아래 (반원 안쪽) 로 들어간다는 것은 지배적인 점이 극대가 아니라 안장이라는 뜻이고, [KDK] 의 "문턱 아래에서는 안장이 지배" 와 같은 방향이다 (S/assembly.tex:137 Problem 5). [E] 의 T 식은 n > 1 에서 맞는 후보가 아니다. 다른 식 (y' 을 반원 안쪽에서 최적화한 것) 이 필요하고, 그때는 [E] Prop 4.1 의 하계 (극대점의 음함수 정리 연속) 도 다시 짜야 한다. 이 원고의 틀로는 닿지 않는다.

## 6. 원고에 반영할 수정 목록

필수 (진술을 넓히려면):
1. S/intro.tex:37-46: thm:main 진술을 3.4 로. `0 < delta < 1` 삭제, `I_b` 정의 `n(p) < 1`, (a) 를 열린 구간으로, 상수 (a, rho).
2. S/intro.tex:56, 60: 끝점 설명 교체 (닫힌 쪽 없음, `R = t_a sqrt(rho b)`), 60행 끝의 수치 예 `(a,rho,delta) = (3,0.5,0.1)` 는 delta = 0.1 로 계산한 값이므로 다시 계산하거나 "with the lower end at n = 0.9" 라고 명시.
3. S/intro.tex:95: Limitations 4 를 "The end n = 1 is not included, and the convergence in (c) is not uniform as n -> 1 (the spectral gap of the Hessian at tau is `sqrt B (1-n)^2/n`). Energies below the one at which n = 1 are not treated; there condition (C3) fails for the function T of (1.3) (numerically and by a limit computation)." 로.
4. S/intro.tex:114, NOTATION.md:11, 14, 17: 상수 의존성 (a, rho), 구간 정의.
5. S/data.tex:339-344, 381-397: lem:interval 을 3.1 로.
6. S/data.tex:425-429, 455: prop:c0 (d) 를 3.2 로.
7. S/c3.tex:2, 34, 492, 676, 681, 697: 3.3. Remark (d) 는 "The section uses n only through n <= 1 (Lemmas c3-dual, c3-M) and n < 1 (Proposition 3.2 of [E])." 로.
8. S/c1.tex:223, S/parity.tex:354, 376: "and delta > 0", "(a,rho,delta)" 삭제.
9. S/assembly.tex:32, 54, 57, 59, 61-65, 69: 3.5.
10. S/assembly.tex:134 Problem 2 ("Remove delta") 삭제. Problem 5 에 5.2 의 관찰을 한 문장으로 (선택).
11. S/abstract.tex:2: "a threshold that depends on (a,rho,delta)" 를 (a,rho) 로, 구간 서술 (아래 끝이 n = 1, 포함 안 됨) 을 맞춘다.

권장:
12. 수치 절 (S/assembly.tex:106-112) 에 n = 0.99 ~ 1 의 점을 추가. 지금 원고는 "Numerical checks reach n = 0.95" (S/intro.tex:95) 이다. 이 폴더의 108점을 쓰려면 스크립트가 m4_num 구현에 의존한다는 점을 밝힐 것.
13. c2, c1, parity 본문을 "n <= 1 만 쓴다" 는 관점으로 한 번 더 줄 단위 검토 (나는 c2 본문을 다시 검증하지 않았다. c2.tex:61 의 상시 가정은 `n <= 1`).

하지 말 것: n = 1 끝점 포함 (5.1 은 [E] 를 고쳐야 함), n > 1 에 대한 주장.

## 7. 재현

```
cd x3_delta
./run_d1.sh                                   # 12개 작업 병렬, 전체 약 50초 (가장 긴 작업 48초), out_d1_*.txt
~/Projects/mdo/.venv/bin/python -W ignore d1_nscan.py 3 0.5 2560            # 한 조합, 약 11초
~/Projects/mdo/.venv/bin/python -W ignore d1_nscan.py 8 0.8 1000000 0.999,1,1.001   # n 목록 지정
~/Projects/mdo/.venv/bin/python -W ignore d2_endpoint.py > out_d2.txt        # 약 7초
```

## 8. 실수 기록

- 첫 실행에서 n 목표점을 이분법 (자릿수 x 3.4 회, 매번 u 방정식도 이분법) 으로 다듬어 b = 1e6 작업이 120초를 넘겼다. 할선법 12회로 바꿔 해결. `d2_endpoint.py` 도 b = 1e8 에서 자릿수를 2R/ln 10 으로 잡아 시간 초과, 자료만 계산하므로 60자리로 고정.
- n = 1 행에서 `n > 1` 분기를 계산된 n (1 + 1e-76) 으로 판정해 가능 점 하계가 쓰레기 값 (-6.63) 이 나왔다. 목표값 `nt` 로 판정하도록 고침. 최종 출력에는 없다.
- 규칙 초안 (읽기 전용 작업이라 보고에만): "고정밀 스크립트에서 점 찾기는 낮은 자릿수 이분법 + 높은 자릿수 할선 몇 회로 하고, 필요한 자릿수는 그 스크립트가 계산하는 양 (자료만인지, 공분산 역행렬인지) 에 맞춰 정한다."
