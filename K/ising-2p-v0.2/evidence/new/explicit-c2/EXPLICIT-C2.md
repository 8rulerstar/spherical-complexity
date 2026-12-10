# 정리 8.1 (th:X) 의 명시 구간 넓히기: p=4 의 c<9/16, p=6, p=5 (2026-12-10)

표시는 ../explicit-c/EXPLICIT-C.md 와 같다: **[인증]** 바깥 반올림 구간 산술, **[증명]** 논증, **[증명 개요]** 손 논증이 있으나 검토 전, **[수치만]** 부동소수.
판정은 AI 기준, 사람 검토 없음. 근거 `logs/파일:줄` 은 이 폴더 기준.
원고 패키지와 explicit-c/ 는 고치지 않았다. 스크립트는 explicit-c/calc 의 사본을 calc/ 에 두고 고쳤다 (2절).

## 0. 결론 (p=6 far 범위는 5절이 최신)

**p=4 [인증, 정리 8.1 과 같은 의존 위에서]: 정리 8.1 의 결론 1-3 이 c ∈ [569/1024, 9/16] = [0.5556640625, 0.5625] 에서도 성립.** 기존 [9/16,1) 과 합쳐 c ∈ [569/1024, 1).
- near (0<q≤QN): [71/128, 143/256] 은 QN=1/16 (logs/p4_near_l2.log:30,45,58,72, DONE :73), [143/256, 9/16] 은 QN=1/8 (logs/p4_near_l1.log:16,29, DONE :30). 모든 cbox 에서 worst/q⁴<0, D'>0, ȳ>0.44.
- far (QA≤q<1): [569/1024, 285/512] QA=3/64 (logs/p4_far_l5.log:91, min_lb=3.824e-13, 4951초), [285/512, 143/256] QA=3/64 (logs/p4_far_l3.log:65,128, min_lb 2.373e-13, 4.925e-12), [143/256, 9/16] QA=7/64 (logs/p4_far_l1.log:65,128, min_lb 9.4e-10, 5.0e-10). Smin ≥ 0.0941, q1 ≤ 0.9620.
- 덮개: calc/check_cover_c2.py 4 569/1024 9/16 → near GAPS none, far GAPS none, BAD none (QA<QN 포함). E_t(c)>1/2: logs/check_Et_half_p4.log:2 ([71/128, 9/16], 1/1024 상자 8개).
- **여유가 매우 작다.** far 최소 하계 2.4e-13 ~ 3.8e-13 (c<143/256). 바깥 반올림이라 양수면 인증이지만, 이 c 에서 방법이 한계에 닿아 있다는 신호다. near 의 최소 여유는 [71/128, 569/1024] 의 -4.6e-8 (q⁴ 단위).
- c ∈ [71/128, 569/1024] = [0.5547, 0.5557]: near 는 인증 (p4_near_l2.log:30), far 는 실행 중 (5절). 그 아래 c<71/128 은 시도하지 않았다 (A_c(E_t) 가 0.553125 와 0.55625 사이에서 부호를 바꾸므로 [수치만, near-one.tex sec:c0] near 판정식 자체가 곧 실패할 것으로 예상).

**p=6 [인증, 아래 의존 위에서]: near 는 c ∈ [1/2, 1] 전체 인증, far 는 [1/2, 61/64] 인증 (p6_far_01-29 DONE; 12:25 의 check_cover_c2.py 판정은 [1/2, 29/32] 까지였고 27-29 는 그 뒤 DONE 줄로 확인, 판정 재실행은 안 함), 나머지는 실행 중.**
- near QN=5/16: logs/p6_near_a.log:214 ([1/2,3/4], 32 상자, worst/q⁴ -2.8e-5), logs/p6_near_b.log:389 ([3/4,1], 32 상자, worst -7.6e-7). E_t>1/2: logs/check_Et_half_p6.log:2.
- far QA=9/32 (<5/16): logs/p6_far_01.log ~ p6_far_26.log 의 cbox 줄 (c-상자 폭 1/128). 완료분 min_lb ≥ 1.37e-4, Smin ≥ 0.1086, q1 ≤ 0.9545. 작업당 120-680초.
- 짝수 p 라 q<0 은 짝성. 일반 p 코드의 p=6 점검: logs/check_consistency_p6.log (a_0=2Σ, a_2=κD/2, U≥Ψ) [수치만].
- c<1/2 (p6_near_c, p6_far_lo01-08, [3/8,1/2]) 는 대기열에 있다. 이쪽은 E_t>1/2 확인 (check_Et_half_c2.py 6 3/8 1/2 16) 도 아직 안 돌렸다.

**p=5 [부분, 미검토 의존 있음]: near 시험 상자 [1/2, 33/64] 만 양쪽 부호 통과** (logs/p5_near_tp.log:11, worst/q⁴ -4.8e-4; logs/p5_near_tm.log:9, -3.6e-3). 이 판정은 3절의 a_1=a_3=0 (증명 개요, 검토 전) 에 의존한다. 나머지 p=5 near/far 는 대기열 (5절). E_t>1/2: logs/check_Et_half_p5.log:2.

## 1. 정리 8.1 의 사슬 중 c, p 에 따라 다시 확인한 것

정리 8.1 의 사슬 (EXPLICIT-C.md 1절) 은 c-상자마다 다음을 요구한다. 새 범위에서 각 항목의 근거:
- D 의 τ-단조와 ȳ>-1: near 로그 각 cbox 줄의 `D'>=`, `ybar>=` [인증].
- 0<q≤QN: near 로그 cbox 줄 `worst/q^4<0` [인증]. QA≤q≤q1 과 q1≤q<1: far 로그 cbox 줄 `min_lb>0`, `Smin>0` [인증], 끝점 논증 CE 7절 [증명].
- QA<QN (겹침): calc/check_cover_c2.py 가 c-상자마다 확인.
- E_t(c) > 1/2: calc/check_Et_half_c2.py (logs/check_Et_half_p4.log, p5, p6) [인증].
- q<0: p 짝수면 Ψ(-q)=Ψ(q) (CE 4절). p 홀수는 3절.
- p 의존 공식: Ψ''(0)=κD, 경로 1차 도함수, τ 매개 (CE 3절, 5.1절) 는 원래 일반 p≥3 으로 유도되어 있다 (CE PROOF.md 3절 "설정. 0<c<1, p≥3"). Σ_c(e) ≤ log2-e² 도 p 무관 (코시-슈바르츠).
  수치 대조 logs/check_consistency_p6.log: p=6 의 c=0.5-0.999 에서 a_0=2Σ, a_2=κD/2 (1e-15), U≥Ψ [수치만]. p=4 는 logs/check_consistency_p4.log 가 explicit-c 로그와 같은 줄.

## 2. 코드 변경 (calc/, explicit-c/calc 대비)

모든 변경 줄에 `[explicit-c2]` 주석. p=4 경로는 비트 단위로 그대로 (분기).
1. modelc.py: `P` 를 모듈 전역으로 두고 호출자가 정한다. set_c 의 `assert P==4` 삭제, p≠4 이면 A=p/2-(p/2-1)c, BB=p(p-1)/2-(p(p-1)/2-1)c. xis 는 p≠4 이면 ξ=q²(q^{p-2}+c(1-q^{p-2}))/2, ξ'=q((p/2)q^{p-2}+c(1-(p/2)q^{p-2})). 나머지 (gamma, pair_upper, tau_quantities, sigma_lower_chord, path_coeffs) 는 원래 P 일반식이라 그대로.
2. certnear_c.py: 6번째 인자 p (기본 4), 환경변수 SIGN (기본 +1). fit_path 의 pair.Psi 인자 4 → p. 홀수 p 에서 SIGN=-1 이면 q=-x (x∈[0,QN]) 로 TM 을 만든다.
   홀수 p 판정식은 A_2/x² + a_4 + a_5x + a_6x² + a_7x³ + a_8x⁴ + Rx⁵ (a_1=a_3=0 은 3절의 증명 개요에서), 그리고 계산된 a_1, a_3 구간이 0 을 포함하지 않으면 그 상자를 실패로 둔다.
3. certfar_c.py: 6번째 인자 p, SIGN. 시행점용 float S_0 = √(c+(1-c)p/2) (원래 √(2-c)). SIGN=-1 이면 jet 변수 Q 를 -Q 로, continuation 과 시행점도 -q.
4. check_consistency.py: 인자 p 와 c 목록.
5. 새 파일: check_cover_c2.py (check_far_cover.py 의 개작: near/far 둘 다, p, 부호, c 범위 인자, QA<QN 을 겹치는 c-상자끼리 확인), check_Et_half_c2.py (check_Et_half.py 의 개작: p, c 범위 인자), run_queue.sh (작업 대기열).
6. p4_near_l1, p4_near_l2, p4_far_l1 은 2번의 SIGN 패치 전 코드로 돌았다 (헤더에 sign 없음). 짝수 p 경로는 패치 전후 같다 (분기만 추가).

## 3. 홀수 p (p=5) 에서 짝성에 기대던 곳

1. **q<0 쪽.** 짝수 p 는 Ψ(-q)=Ψ(q) (CE 4절) 로 q>0 만 인증했다. 홀수 p 는 ξ'(q) 가 홀함수가 아니라 이 대칭이 없다. 그래서 near, far 모두 SIGN=-1 로 q<0 을 따로 돌린다.
2. **끝점 덮개 (|q|≥q1).** CE 7절의 Ψ ≤ Σ + H(w_q) 논증은 q 부호를 쓰지 않고 H((1+q)/2)=H((1-q)/2) 이므로 q≤-q1 에도 같은 q1 이 쓰인다 [증명, CE 7절을 다시 읽어 확인; 검토 전].
3. **U 의 홀수 계수.** 짝수 p 코드는 U 가 짝함수라서 a_1=a_3=a_5=a_7=0 으로 두었다. 홀수 p 는 a_5, a_7 을 판정식에 넣었다. a_1, a_3 은 다음 이유로 0 으로 둔다 [증명 개요, 검토 전]:
   - U'(0) = Ψ'(0) (q=0 경로점이 정확한 안장점, ρ(0)=0, 포락선) 이고 Ψ'(0)=0: 엔트로피 항 H'(1/2)=0, 두 블록 기여는 w_±'=±1/2 와 블록 대칭으로 상쇄, ∂_r j|_{r=0}=0, 가우스 항 ½yᵀΓ'(0)y 는 Γ'(0) 의 0 아닌 성분이 모두 Δ 를 포함하고 y_Δ=0 이라 0 (p≥4 면 ξ_p 항이 Γ'(0) 에 없음).
   - a_3: q↦-q 와 블록 교환 대칭 S 를 깨는 것은 ξ_p 항뿐이고 Γ 에서 O(q^{p-2}) (Cov(Δ,Δ') 의 ξ_p''), r 에서 O(q^{p-1}). Γ 의 섭동 δΓ 이 Ψ 에 주는 1차 변화는 ½yᵀδΓy 이고 대칭 깨짐 성분은 Δ-Δ' 이며 안장점에서 y_Δ=O(q) 이므로 기여는 O(q^{p-2}·q²)=O(q^5) (p=5). 따라서 Ψ(q)-Ψ(-q)=O(q^5), Ψ'''(0)=0. U-Ψ=O(q⁴) (경로 오차 O(q²)) 이므로 U 의 a_3 = Ψ'''(0)/6 = 0.
   - 이 논증에서 "Ψ 의 Γ-의존이 -½xᵀΓ^{-1}x 의 sup 으로만 들어간다" 와 "섭동 2차 항이 O(q^6)" 은 손으로 끝까지 쓰지 않았다. 이 항목이 p=5 인증의 미검토 의존이다.
   - 수치 대조 [수치만, 스크립트는 scratchpad, 로그 없음]: p=5, c=0.5/0.75/0.95, τ=0.9/1.2 의 12 점에서 계산 a_1, a_3 구간이 0 을 포함 (폭 ≤ 2.2e-12), a_5 는 ±0.007 ~ ±0.25 로 0 아님, U-Ψ ≥ 0 (q=0.05, 0.15, 양쪽 부호).
   - a_3≠0 이면 E_t 바로 아래에서 쌍 조건 자체가 깨진다 (κD/2·q² + a_3q³ + a_4q⁴ 의 최대가 D→0 에서 양). 그래서 이 항목은 방법의 전제이지 여유의 문제가 아니다.
4. τ 매개, D, κ, Ψ''(0)=κD, Σ 하계는 p 홀짝과 무관 (CE 3절은 p≥3 일반).

## 4. 실패와 기록

- **p4_far_l2 (중단, 결과 없음).** [71/128, 143/256] 을 4 상자 (폭 1/1024), QA=3/64 로 시작. cbox 0 ([1136/2048, 1137/2048] 을 포함하는 맨 아래 상자) 의 마지막 e-띠에서 38분 진행이 없어 10:38 에 내가 kill (logs/p4_far_l2.log 마지막 줄). 같은 폭의 바로 위 상자 (p4_far_l5) 가 82분 걸려 통과한 것을 보면, 실패가 아니라 시간이 모자랐을 가능성이 있다 [추정]. 그래서 이 상자를 둘로 나눠 p4_far_l6a, l6b 로 다시 돌리는 중.
- **느린 이유 [추정, 코드 읽기 기준].** 마지막 띠 (e ≈ E_t) 에서 상자 수가 반복마다 1.3-1.6배로 늘고 (p4_far_l5.log 의 `it` 줄, 예 it 18: 10382 상자), 반분된 상자마다 시행점을 pair.Psi Newton (최대 100회 × 되짚기 20회) 으로 다시 구한다. 수렴이 나쁜 상자가 많으면 한 반복이 30분을 넘는다 (it 25 → 다음 반복 약 38분). e>E_t 제외 판정이 시행점 계산 뒤에 있어서, 결국 제외될 상자도 시행점을 먼저 계산한다. 규칙 초안: "far 의 제외 판정 (e>E_H) 은 시행점 계산 앞에 둔다" (코드는 고치지 않음; 바꾸면 이미 돈 로그와 상자 수가 달라짐).
- **진행 출력 부족.** 처음 far 는 띠 안의 반복 진행을 찍지 않아 p4_far_l2 가 멈췄는지 느린지 구분할 수 없었다. certfar_c.py 에 띠 안 4번째 반복부터 `it` 줄을 추가 (10:39, p4_far_l5 부터 적용). 규칙 초안은 explicit-c 6절의 "단위 작업마다 flush 출력" 과 같다: 반분 루프의 반복 단위까지 포함.
- **QA 선택.** near QN=1/16 에 맞춰 far QA=3/64 로 내리면 q 가 작은 쪽 (M ≈ a_4q⁴ ≈ 1e-8) 이 far 에 들어와 느려진다. [143/256, 9/16] 은 near QN=1/8, far QA=7/64 로 13분 (p4_far_l1) 이었고, [285/512, 143/256] 은 QA=3/64 로 73분 (p4_far_l3). 어느 쪽이 지배적인지는 같은 c 로 대조하지 않아 미확인.
- **프로세스 수 세기.** 처음 대기열 스크립트가 `pgrep -f python` 과 `pgrep -f cert...` 로 셌는데, 다른 에이전트의 같은 이름 스크립트 (manuscript/.../explicit-c/calc 의 certnear_c.py) 와 셸 명령줄까지 세어 작업이 시작되지 않았다. 조정자 지시의 ps 명령과 "작업 폴더가 explicit-c2/calc 인 것만 내 작업" (lsof cwd) 으로 바꿈 (run_queue.log 의 restart 줄들).
- 실패 (FAIL 줄) 는 아직 없다.

## 5. 실행 현황 (2026-12-10 13:2x 갱신: 맥미니 계산 전부 중지)

**중지.** 조정자가 맥미니의 run_queue.sh 와 p4_far_l6a, p4_far_l6b, p6_far_30 을 kill 했다 (사용자가 계산을 맥북으로 옮김). 지금 맥미니에서 도는 explicit-c2 작업은 없다.
- p4_far_l6a, l6b (p=4, c∈[1136/2048, 1138/2048], QA=3/64): 12:23-12:24 시작, cbox 줄 없이 중단, 결과 없음. 따라서 p=4 far 는 여전히 [569/1024, 9/16] 까지 (0절).
- p6_far_30 (c∈[61/64, 31/32]): 13:12 시작, cbox 줄 없이 중단. p6_far_27-29 는 끝남 (min_lb ≥ 3.4e-5, logs/p6_far_29.log 의 DONE 줄). **p=6 far 인증 범위는 [1/2, 61/64]** (p6_far_01-29 DONE). 남은 것 [61/64, 1] (p6_far_30-32).
- p4_far_l2 는 queue.txt 에서 주석 처리 (l3, l5, l6a, l6b 로 대체, 다시 돌리지 않음).
- 아직 안 돈 것: p6_far_31, p6_far_32, p6_near_c, p6_far_lo01-08 (c∈[3/8,1/2]), p5_near_pa/ma/pb/mb, p5_far_p01-64, m01-64.

**맥북에서 이어 돌리기.**
1. 17-ising-2p 폴더 통째로 복사 (certnear/certfar 가 ../../second-moment/calc, ../../annealed/calc 를 import 하므로 explicit-c2 만으로는 안 된다). numpy, scipy 가 있는 python 필요.
2. `cd 17-ising-2p/explicit-c2/calc; PY=/path/to/python3 nohup ./run_queue.sh >> ../logs/run_queue.log 2>&1 &`
   - 한도 기본값: 내 cert 작업 동시 3개 (MAXOWN), 전체 python 프로세스 8 미만 (MAXPY), 1분 부하 10 미만 (MAXLOAD). 환경변수로 바꿀 수 있다.
   - "# DONE" 이 있는 로그의 작업은 건너뛴다. FAIL/Traceback 이 있는 로그는 다시 돌리지 않고 남겨 둔다.
   - DONE 없는 로그 (중단된 작업) 는 TAG.partN.log 로 이름을 바꾸고, 끝난 cbox 수 k 를 세어 남은 c 범위 [C_LO+(C_HI-C_LO)k/NC, C_HI], NC-k 상자로 다시 시작한다 (마지막 미완 cbox 는 버림). part 로그의 끝난 cbox 줄은 check_cover_c2.py 가 그대로 센다.
   - 최근 15분 안에 쓰인 로그는 "다른 runner 가 돌리는 중" 으로 보고 건드리지 않는다. 복사로 mtime 이 새로 찍혔으면 처음 15분은 그 작업이 대기한다 (그 뒤 재시작).
3. 진행: `tail ../logs/run_queue.log`, 작업별 `grep -h '^cbox\|DONE\|FAIL' ../logs/<TAG>.log`.
4. 덮개 판정: `$PY -B check_cover_c2.py 4 1136/2048 9/16`, `... 6 1/2 1` (c<1/2 까지 돌렸으면 `6 3/8 1`), `... 5 1/2 1 1,-1`.
5. p=6 의 c<1/2 를 결론에 쓰려면 `$PY -B check_Et_half_c2.py 6 3/8 1/2 16` 으로 E_t>1/2 도 확인.
6. 멈추기: `pkill -f run_queue.sh`, 그다음 cwd 가 explicit-c2/calc 인 cert 작업만 kill (`for p in $(pgrep -f 'cert(near|far)_c.py'); do lsof -a -p $p -d cwd -Fn | grep -q explicit-c2/calc && kill $p; done`).
7. 이 문서 0절은 자동으로 갱신되지 않는다. 결론에 쓰기 전에 4번 판정을 다시 돌린다.

run_queue.sh 변경 (맥북판): python 경로는 $PY (기본 python3), 경로는 스크립트 위치 기준, 위 재시작 규칙, 한도 8/10, 내 작업 판정은 cwd 기준 유지. 문법 확인 (`zsh -n`) 과 재시작 범위 계산 (임시 로그로 k=2/6 → `15/16 1 4`) 만 시험했고, 실제 작업 시작은 시험하지 않았다 (계산 중지 지시).

## 6. 파일 (모두 이 폴더에 새로 만듦)

- `EXPLICIT-C2.md` (이 문서), `queue.txt` (작업 목록).
- `calc/`: 사본 그대로 iv.py, jet.py, tm.py, taurange.py, check_Et_half.py, check_far_cover.py, test_modelc.py. 고친 사본 modelc.py, certnear_c.py, certfar_c.py, check_consistency.py (2절). 새 파일 check_cover_c2.py, check_Et_half_c2.py, run_queue.sh, watchdog_l5.sh (p4_far_l5 를 12:30 까지 못 끝내면 kill 하려던 감시, l5 가 12:22 에 끝나 스스로 종료).
- `logs/`: check_consistency_p4.log, check_consistency_p6.log, check_Et_half_p4/p5/p6.log, p4_near_l1/l2.log, p4_far_l1/l2(중단)/l3/l5.log, p4_far_l6a/b.log (중단, 결과 없음), p6_near_t1/a/b.log, p6_far_01-30.log (30 은 중단), p5_near_tp/tm.log, run_queue.log. 맥북에서 이어 돌리면 TAG.partN.log 와 새 로그가 생긴다. 모든 로그 첫 줄이 실행 명령.
- scratchpad (작업 폴더 밖, 지워질 수 있음): odd_a3.py (3절 수치 대조), patch2.py.
