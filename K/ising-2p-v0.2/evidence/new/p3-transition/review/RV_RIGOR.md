# RIGOR.md 독립 검토 기록 (2026-12-10)
- 1차: 수학 오류 없음. 필수 1 (okA/okP 와 허용 조건 "정확히 일치" 주장, RIGOR:38,:60) → (a) 게이트 띠 논증 [증명] + (b) k0>=0.728 [인증] (logs/k0_bound.log:3) 로 반영. 권고: KT:7 주석, tm.py:107 꼬리 상수 → calc/tm_ivtail.py, kTM_main_ivtail.log 360/360.
- 2차(국소): 필수 없음. 권고: kTM 로그 머리에 TM_IVTAIL 출력.
- 미확인(의심 아님): 8.1 의 k̄(x*)=2-ȳ 끝까지 재유도, RIGOR:106 의 β<0 쪽 Lemma B(vi).
- 스크립트: review/rigor/ (chk1.py, chk2.py).
