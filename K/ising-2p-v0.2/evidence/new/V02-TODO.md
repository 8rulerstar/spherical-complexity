
## Lemma Q1 (∂_qΨ(0)=0) 해석 검토 통과 (2026-12-10)
- 독립 검토: THEOREM-T.md:158-167 증명 맞음, 필수 수정 없음. p=3 의 M_3 계수 3(1-c)/4 직접 유도로 확인. 수치 D(h)=O(h²), 외삽 잔차 ≤1e-12. 기록·스크립트 review-q1/ (q1.py, q1.log).
- 의존: Lemma S 매끄러움 = G4 (THEOREM-T.md:91, :337, 생략한 표준 세부). 정리 T 전체가 이미 같은 G4 에 기대므로 Q1 만의 추가 의존은 아님.
- v0.2 반영: pairs.tex:42-44 의 "review checked only numerically" 단서를 "reviewed analytically; relies on the smoothness detail G4" 로 교체하고, 라벨 예외 목록(정리 T, T_Ω, N, 8.1, Cor 6.2)에서 이 항목 제거 검토.
- 권고 반영 예정: THEOREM-T.md:160 에 Γ(0)𝒮=𝒮Γ(0), :161 을 "Γ(-q)=𝒮Γ(q)𝒮, 교차항 (-1)^k" 로.

## cf3.py 의 실패 신호 (p3-transition 코드 검토 review/s9 권고 1, 2026-12-10)
- EV:odd-p-trunc/calc/cont/cf3.py:102 (FAIL), :108 (too many splits) 가 맨 `raise SystemExit` 라 종료 코드 0. :72 는 Smin≤0 인 띠를 "skip" 줄만 남기고 계속.
  그래서 셸의 `||` 나 종료 코드, DONE 줄로는 실패를 못 잡는다. v0.2 에서 `raise SystemExit(1)` 로 바꾸고 skip 도 실패로 셀 것.
- 기존 결과에는 영향 없음: 검토자가 p3-transition 과 원고 패키지의 cf3 로그 전부에서 skip, FAIL, too many 줄 0 을 확인. p3-transition 은 calc/check_strips.py (구간마다 strip 줄 = NS assert) 로 다시 확인.
- 부동소수 경계: 소수 0.2615, 0.68 을 float 로 넘기면 fl(0.2615) = 0.2615+1.0e-17, fl(0.68) = 0.68+4.9e-17. 원고의 경계 표기는 fl 값으로 쓰거나 한 ulp 내려 다시 돌릴 것.

## kTM.py 의 B 계산에서 float A0*A0 (p3-range 작업 중 발견, 2026-12-10)
- p3-transition/calc/kTM.py:195 (12-10 오후 판) `Bv=d['kappa']-k0.recip()*(A0*A0)` 의 `A0*A0` 는 부동소수 곱이라 반올림 방향이 보장되지 않는다 (상대 1 ulp). B 의 하계가 1 ulp 과대일 수 있어 a2a=½·D_hi·B_lo 의 상계성이 엄밀히는 깨진다 (영향은 1e-16 상대, 결과는 바뀌지 않을 것 [추정]).
- 고침: IV(A0).sqr() 로 감쌀 것. p3-range/calc/kTMa.py 는 이미 그렇게 함 (check 의 Bv 줄). v0.2 에서 kTM.py 와 그 로그를 다시 돌리거나 주석으로 남길 것.

## RIGOR 검토 (2026-12-10 밤, p3-transition/review/rigor)
- THEOREM-T.md:263 (T_Ω 허용 쌍대): "τ 항까지 포함한 s 의 이차형식이 음정치" 를 "e (게이트) 를 고정한 (t,k_a) 의 이차형식이 음정치, 즉 1−2τ·Var(k_a|x)>0 와 Ptt≻0" 로 고칠 것.
  문자 그대로 읽으면 1−4τ>0 이라 구현 조건보다 강하다. 게이트로 충분한 이유는 p3-transition/RIGOR.md 10.1 (a).
- certify-even/calc/tm.py:107 의 Φ₂ 꼬리 상수가 부동소수 거듭제곱과 1.000001 여유. 바깥 반올림 IV 로 바꿀 것 (p3-transition/calc/tm_ivtail.py 가 그 판; kTM 재실행 결과 같음).
