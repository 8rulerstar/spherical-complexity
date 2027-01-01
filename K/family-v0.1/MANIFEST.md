# MANIFEST (family-v0.1)

조립 2027-01-01. 이 묶음은 원고와, 원고가 `\texttt` 로 부르는 수치 확인 스크립트를 모은 것이다. 스크립트는 고정밀 수치 대조이며 증명의 일부가 아니다. `.md` 파일은 한국어 작업 노트이고 내용은 고치지 않았다 (경로만 가림).

## 1. 구성

- `family.tex`, `family.pdf`, `sections/*.tex` (9개): 원고.
- `check/`: 확인 스크립트. 원고가 부르는 상대 이름 (예: `fp1/v1_exact.py`) 은 `check/` 기준이다.
- `check/red.py`, `check/fam.py`: 작업 폴더 최상위에 있던 공통 모듈 (lemAR, lemDC, fp3, t0end 가 가져다 씀).
- `check/E/`: [E] (energy-exponent v0.1) 의 `check/` 에서 가져온 `identities.py`, `replica.py`, `table.py`. 거의 모든 스크립트가 `identities.py` 를 가져다 쓴다. [E] 의 `tests.py` 는 [E] 의 `cert/` 폴더가 있어야 돌아서 넣지 않았다.
- `replay.py`: 원고가 인용한 스크립트 14개를 차례로 돌린다 (약 40초).
- `SHA256SUMS`: 이 파일을 뺀 모든 파일의 SHA-256. 확인은 `shasum -a 256 -c SHA256SUMS`.

## 2. 원고의 이름 -> 묶음 안 경로

원고에서 폴더를 붙여 부른 이름 (`fp1/...`, `fp2/...`, `gapM/...`, `lemAR/...`, `e1check/red3.py`, `x3_delta/d2_endpoint.py`) 과 폴더 이름 (`fp1`, `gapM`, `lemAR`, `t0end`, `refB`, `m4_num`, `m9_parsec`, `x3_delta`) 은 `check/` 아래에 그 이름 그대로 있다. 폴더 없이 부른 이름은 아래와 같다.

| 원고의 이름 | 부르는 곳 | 묶음 안 경로 |
|---|---|---|
| `table1.md` | assembly.tex 표 1 | `check/t0end/table1.md` |
| `r12.py` | assembly.tex 표 1 | `check/t0end/r12.py` |
| `c3t.py` | assembly.tex 표 1 | `check/t0end/c3t.py` |
| `s4_c2c3_parity.py` | assembly.tex (홀수 b) | `check/m9_parsec/s4_c2c3_parity.py` |
| `v5_c1.py` | c1.tex (2곳) | `check/fp3/v5_c1.py` |
| `s8c_max.py` | c1.tex | `check/lemDC/s8c_max.py` |
| `v3b_coef.py` | c3.tex | `check/fp3/v3b_coef.py` |
| `s4_const.py` | c3.tex | `check/gapK/s4_const.py` |
| `v1 ... v6` | c3.tex 주의 (e) | `check/fp3/v1_A0.py, v2_base.py, v3_dual.py (+ v3b_coef.py), v4_W.py (+ v4b_Wred.py), v5_c1.py, v6_D1.py` |
| `s1 ... s4` | c3.tex 주의 (e) | `check/gapK/s1_table.py, s2_coef.py, s3_D1.py, s4_const.py` |
| `identities.py` | parity.tex ("its script", 곧 [E] 의 스크립트) | `check/E/identities.py` |
| `t1_check.py` | parity.tex | `check/x1_parity/t1_check.py` |
| `t2_scan.py` | parity.tex | `check/x1_parity/t2_scan.py` |
| `t3_lemmas.py` | parity.tex | `check/x1_parity/t3_lemmas.py` |
| `m8lib.py` | parity.tex | `check/m8_parity/m8lib.py` |
| `s2_lemmas.py` | parity.tex (2곳) | `check/m8_parity/s2_lemmas.py` |
| `s1_scan.py` | parity.tex | `check/m8_parity/s1_scan.py` |
| `hunt33` | assembly.tex ("not rechecked for this text") | 묶음에 없음 (작업 폴더에서도 찾지 못함) |
| `K/energy-exponent-v0.1` | references.tex | [E] 의 공개 폴더 이름. 묶음에는 그 check/ 일부만 check/E/ 로 있음 |

주의: `c3.tex` 의 "v1 to v6", "s1 to s4" 를 fp3 와 gapK 로 읽은 것은 조립한 쪽의 판단이다 (두 폴더의 노트 P3.md, K.md 가 그 절의 유도 노트다). `identities.py` 는 `check/m4_num/t0_identities.py` 가 아니라 [E] 의 스크립트다 (원고 문장이 "its script" 라고 [E] 를 가리킨다).

## 3. 실행 결과

조건: Python 3.15.2, mpmath 1.4.1, numpy 2.5.5, scipy 1.18.1, 스크립트가 있는 폴더에서 `python -W ignore 스크립트 [인자]`, 하나당 제한 90초. 첫 회는 6개, 인자 있는 것과 재시도는 4개를 동시에 돌렸으므로 시간은 혼자 돌릴 때보다 길게 나왔다. 실행 중에 묶음 안 파일을 쓰거나 바꾼 스크립트는 없었다 (실행 전후 해시 비교). "끝까지 돎" 은 종료 코드 0 이라는 뜻이고, 출력 값의 판정은 하지 않았다.

| 스크립트 | 인자 | 결과 | 초 | 비고 |
|---|---|---|---|---|
| `E/identities.py` |  | 끝까지 돎 | 1 |  |
| `E/replica.py` |  | 끝까지 돎 | 0 |  |
| `E/table.py` |  | 끝까지 돎 | 0 |  |
| `e1check/common.py` |  | 끝까지 돎 | 0 | 공통 모듈 (출력 없음) |
| `e1check/mktable.py` |  | 실패 | 0 | t1_*.txt 입력이 작업 폴더 원본에도 없음 (FileNotFoundError) |
| `e1check/red3.py` | `4 .6 .45 2560` | 끝까지 돎 | 0 |  |
| `e1check/t0.py` | `4 .6 .45 2560` | 끝까지 돎 | 0 |  |
| `e1check/t1.py` | `4 .6 .45 2560` | 끝까지 돎 | 0 |  |
| `e1check/t3.py` | `4 .6 .45 2560` | 끝까지 돎 | 0 |  |
| `fam.py` |  | 끝까지 돎 | 0 | 공통 모듈 (출력 없음) |
| `fp1/lib.py` |  | 끝까지 돎 | 0 | 공통 모듈 (출력 없음) |
| `fp1/v1_exact.py` |  | 끝까지 돎 | 1 |  |
| `fp1/v2_expand.py` |  | 시간 초과 | 90 | 두 번 모두 90초 초과 |
| `fp1/v3_confine.py` |  | 끝까지 돎 | 89 | 89초, 제한에 가까움 |
| `fp1/v4_mono.py` |  | 끝까지 돎 | 40 |  |
| `fp1/v5_c0.py` |  | 끝까지 돎 | 89 | 첫 회 (6개 동시) 초과, 재시도 (4개 동시) 89초에 끝남 |
| `fp1/v6_R.py` |  | 끝까지 돎 | 13 |  |
| `fp1/v7_energy.py` |  | 끝까지 돎 | 39 |  |
| `fp2/p2lib.py` |  | 끝까지 돎 | 0 | 공통 모듈 (출력 없음) |
| `fp2/v1_reduction.py` |  | 끝까지 돎 | 4 |  |
| `fp2/v2_e1.py` | `4 .6 40960` | 끝까지 돎 | 2 |  |
| `fp2/v3_e2.py` |  | 끝까지 돎 | 21 |  |
| `fp2/v4_ends.py` |  | 끝까지 돎 | 6 |  |
| `fp2/v5_c0.py` |  | 끝까지 돎 | 11 |  |
| `fp2/v6_c2.py` | `4 .6 2560` | 끝까지 돎 | 6 |  |
| `fp3/e0.py` |  | 끝까지 돎 | 11 |  |
| `fp3/lib3.py` |  | 끝까지 돎 | 0 | 공통 모듈 (출력 없음) |
| `fp3/v1_A0.py` |  | 끝까지 돎 | 6 |  |
| `fp3/v2_base.py` |  | 끝까지 돎 | 5 |  |
| `fp3/v3_dual.py` |  | 끝까지 돎 | 9 |  |
| `fp3/v3b_coef.py` |  | 끝까지 돎 | 3 |  |
| `fp3/v4_W.py` |  | 끝까지 돎 | 14 |  |
| `fp3/v4b_Wred.py` |  | 끝까지 돎 | 2 |  |
| `fp3/v5_c1.py` |  | 끝까지 돎 | 3 |  |
| `fp3/v6_D1.py` |  | 끝까지 돎 | 2 |  |
| `gapK/klib.py` |  | 끝까지 돎 | 0 | 공통 모듈 (출력 없음) |
| `gapK/s1_table.py` |  | 끝까지 돎 | 9 |  |
| `gapK/s2_coef.py` |  | 끝까지 돎 | 30 |  |
| `gapK/s3_D1.py` |  | 끝까지 돎 | 4 |  |
| `gapK/s4_const.py` |  | 끝까지 돎 | 19 |  |
| `gapM/m1_disk.py` |  | 끝까지 돎 | 51 |  |
| `gapM/m2_touch.py` |  | 끝까지 돎 | 17 |  |
| `gapM/m3_end.py` |  | 끝까지 돎 | 89 | 첫 회 (6개 동시) 초과, 재시도 (4개 동시) 89초에 끝남. 원고가 2번 인용 |
| `gapM/m3b_exact.py` |  | 끝까지 돎 | 4 |  |
| `gapM/mlib.py` |  | 끝까지 돎 | 0 | 공통 모듈 (출력 없음) |
| `lemAR/a1_lemA.py` |  | 끝까지 돎 | 23 |  |
| `lemAR/a2_range.py` |  | 끝까지 돎 | 10 |  |
| `lemAR/r1_pair.py` |  | 끝까지 돎 | 1 |  |
| `lemAR/r2_triple.py` | `3 .3 .35` | 끝까지 돎 | 3 |  |
| `lemAR/r3_deriv.py` |  | 끝까지 돎 | 1 |  |
| `lemAR/rlib.py` |  | 끝까지 돎 | 0 | 공통 모듈 (출력 없음) |
| `lemDC/dc_lib.py` |  | 끝까지 돎 | 0 | 공통 모듈 (출력 없음) |
| `lemDC/s1_closed.py` |  | 끝까지 돎 | 0 |  |
| `lemDC/s2_limit.py` |  | 끝까지 돎 | 2 |  |
| `lemDC/s3_global.py` |  | 끝까지 돎 | 5 |  |
| `lemDC/s4_contact.py` |  | 끝까지 돎 | 1 |  |
| `lemDC/s5_c1.py` |  | 끝까지 돎 | 1 |  |
| `lemDC/s6_wide.py` |  | 끝까지 돎 | 1 |  |
| `lemDC/s7_euler.py` |  | 끝까지 돎 | 0 |  |
| `lemDC/s8_oddb.py` | `4 .6 .45 2561` | 끝까지 돎 | 1 |  |
| `lemDC/s8b_fine.py` | `4 .6 .45 2561` | 끝까지 돎 | 0 |  |
| `lemDC/s8c_max.py` | `4 .6 .45 641` | 끝까지 돎 | 0 |  |
| `m4_num/agg.py` |  | 끝까지 돎 | 0 |  |
| `m4_num/c3.py` |  | 끝까지 돎 | 0 | 공통 모듈 (출력 없음) |
| `m4_num/core.py` |  | 끝까지 돎 | 0 | 공통 모듈 (출력 없음) |
| `m4_num/n10_extra.py` |  | 끝까지 돎 | 19 |  |
| `m4_num/n1_constants.py` |  | 끝까지 돎 | 1 |  |
| `m4_num/n2_interval.py` | `4 0.6 2560` | 끝까지 돎 | 3 |  |
| `m4_num/n3_smallb.py` | `3 0.05 640` | 끝까지 돎 | 19 |  |
| `m4_num/n4_smallR.py` | `4 0.6 2560` | 끝까지 돎 | 3 |  |
| `m4_num/n5_k1choice.py` | `3 0.1 640 0.875` | 끝까지 돎 | 5 |  |
| `m4_num/n6_misc.py` | `band` | 끝까지 돎 | 1 |  |
| `m4_num/n7_band.py` |  | 끝까지 돎 | 4 |  |
| `m4_num/n8_ends.py` | `3 0.5 2560 T0+` | 끝까지 돎 | 4 |  |
| `m4_num/n9_asym.py` |  | 실패 | 12 | ZeroDivisionError. 원본의 n9_out.txt 에도 같은 오류가 기록돼 있음 (REPORT.md: "60초 안에 a=3 만 끝남") |
| `m4_num/scan.py` | `4 0.6 2560 n0.95` | 끝까지 돎 | 2 |  |
| `m4_num/t0_identities.py` |  | 끝까지 돎 | 1 |  |
| `m4_num/t1_c3test.py` |  | 끝까지 돎 | 1 |  |
| `m8_parity/m8lib.py` |  | 끝까지 돎 | 0 | 공통 모듈 (출력 없음) |
| `m8_parity/s0_time.py` |  | 실패 | 6 | TypeError (mpc). 원본 위치에서도 같은 오류 |
| `m8_parity/s1_scan.py` | `4 641 .5` | 끝까지 돎 | 17 |  |
| `m8_parity/s1_summary.py` |  | 끝까지 돎 | 0 |  |
| `m8_parity/s2_lemmas.py` |  | 끝까지 돎 | 44 |  |
| `m9_parsec/lib9.py` |  | 끝까지 돎 | 0 | 공통 모듈 (출력 없음) |
| `m9_parsec/s1_closed.py` |  | 끝까지 돎 | 4 |  |
| `m9_parsec/s2_scan.py` |  | 끝까지 돎 | 24 |  |
| `m9_parsec/s3_model.py` |  | 끝까지 돎 | 4 |  |
| `m9_parsec/s4_c2c3_parity.py` |  | 끝까지 돎 | 1 |  |
| `red.py` |  | 끝까지 돎 | 0 |  |
| `refB/c2lib.py` |  | 끝까지 돎 | 0 | 공통 모듈 (출력 없음) |
| `refB/c3lib.py` |  | 끝까지 돎 | 0 | 공통 모듈 (출력 없음) |
| `refB/core.py` |  | 끝까지 돎 | 0 | 공통 모듈 (출력 없음) |
| `refB/dbg.py` |  | 끝까지 돎 | 2 |  |
| `refB/p1a.py` |  | 끝까지 돎 | 37 |  |
| `refB/p1b.py` |  | 끝까지 돎 | 19 |  |
| `refB/p2a.py` | `3 .3 2560` | 끝까지 돎 | 3 |  |
| `refB/p3a.py` | `3 .3 2560` | 끝까지 돎 | 2 |  |
| `refB/p3b.py` | `3 .3 2560` | 끝까지 돎 | 22 |  |
| `refB/p4.py` | `3 .3 2560` | 끝까지 돎 | 70 |  |
| `refB/p5.py` | `3 .3 2560` | 끝까지 돎 | 2 |  |
| `refB/p6.py` | `3 .3 2560 n.9` | 끝까지 돎 | 3 |  |
| `refB/p7.py` |  | 끝까지 돎 | 6 |  |
| `refB/p7b.py` |  | 끝까지 돎 | 9 |  |
| `t0end/c3t.py` | `4 2560 .6 n.9` | 끝까지 돎 | 3 |  |
| `t0end/d3.py` | `4 .6 2560` | 끝까지 돎 | 2 |  |
| `t0end/e2.py` | `4 .6 2560 T0,n.9` | 끝까지 돎 | 1 |  |
| `t0end/g0.py` |  | 끝까지 돎 | 0 |  |
| `t0end/mk.py` |  | 끝까지 돎 | 0 |  |
| `t0end/r12.py` | `4 .6 2560` | 끝까지 돎 | 6 |  |
| `t0end/t1.py` |  | 끝까지 돎 | 38 |  |
| `t0end/t2.py` | `4 .6` | 끝까지 돎 | 14 |  |
| `t0end/tc.py` |  | 끝까지 돎 | 0 | 공통 모듈 (출력 없음) |
| `x1_parity/t1_check.py` |  | 끝까지 돎 | 0 |  |
| `x1_parity/t2_scan.py` | `4 641 .5` | 끝까지 돎 | 1 |  |
| `x1_parity/t3_lemmas.py` |  | 끝까지 돎 | 27 |  |
| `x1_parity/x1lib.py` |  | 끝까지 돎 | 0 | 공통 모듈 (출력 없음) |
| `x3_delta/d1_nscan.py` | `3 0.5 2560` | 끝까지 돎 | 7 |  |
| `x3_delta/d2_endpoint.py` |  | 끝까지 돎 | 10 |  |

합계: 118개 가운데 끝까지 돎 114, 시간 초과 1, 실패 3. 인자가 필요한 31개는 인자 없이 돌리면 IndexError 로 끝나므로 표의 인자 (노트와 출력 파일에 적힌 값에서 고른 예) 로 돌렸다. 실패 3개는 모두 원본에서도 같은 오류이고 경로 문제가 아니다.

## 4. 필요한 파이썬 패키지

- mpmath (모든 스크립트)
- numpy, scipy (fp3/v3b_coef.py, lemDC/s3_global.py, lemDC/s6_wide.py, refB/p3b.py, refB/p4.py, refB/p6.py, refB/p7.py, t0end/c3t.py, t0end/g0.py)
- python-flint (`check/E/table.py` 만. 다른 스크립트는 쓰지 않음)
- 그 밖에는 표준 라이브러리. 스크립트는 자기 위치 기준으로 서로를 찾으므로 묶음을 어디에 두어도 된다. 다만 자기 폴더의 입력 파일을 읽는 것 (t0end/mk.py, m4_num/agg.py, m8_parity/s1_summary.py, e1check/mktable.py) 은 그 폴더에서 실행해야 한다.

## 5. 묶음에서 고친 것 (원본과 다른 점)

- `.py` 18개: 절대 경로로 된 `sys.path.insert`, `os.chdir`, 파일 경로를 `__file__` 기준 (`_ROOT` = `check/`) 으로 바꿈. 대상: fam.py, e1check/common.py, fp1/lib.py, fp1/v6_R.py, fp2/p2lib.py, fp3/lib3.py, gapK/klib.py, gapM/mlib.py, lemAR/a1_lemA.py, a2_range.py, r1_pair.py, rlib.py, lemDC/dc_lib.py, t0end/tc.py, d3.py, x1_parity/x1lib.py, x3_delta/d1_nscan.py, d2_endpoint.py. 수식과 계산은 그대로.
- `.md` 9개와 출력 `.txt` 10개 (m4_num/n2_out_*.txt, n9_out.txt): 절대 경로를 상대 이름이나 "(작업 폴더)/" 로 가림. 그 밖의 글자는 그대로.
- x3_delta/run_d1.sh: 파이썬 경로를 `${PY:-python3}` 로.
- fp2/p2lib.py 는 찾는 경로에 `e1proof` 를 넣지만 거기서 가져오는 모듈은 없다 (이 폴더는 묶음에 없음).

## 6. 파일 목록

- `./` (4): MANIFEST.md, family.pdf, family.tex, replay.py
- `check/` (2): fam.py, red.py
- `check/E/` (3): identities.py, replica.py, table.py
- `check/e1check/` (8): common.py, mktable.py, red3.py, t0.py, t1.py, t3.py, table1_raw.txt, tables.txt
- `check/fp1/` (16): P1.md, lib.py, v1_exact.py, v1_out.txt, v2_expand.py, v2_out.txt, v3_confine.py, v3_out.txt, v4_mono.py, v4_out.txt, v5_c0.py, v5_out.txt, v6_R.py, v6_out.txt, v7_energy.py, v7_out.txt
- `check/fp2/` (14): P2.md, p2lib.py, v1_out.txt, v1_reduction.py, v2_e1.py, v2_out.txt, v3_e2.py, v3_out.txt, v4_ends.py, v4_out.txt, v5_c0.py, v5_out.txt, v6_c2.py, v6_out.txt
- `check/fp3/` (19): P3.md, e0.py, lib3.py, v1_A0.py, v1_out.txt, v2_base.py, v2_out.txt, v3_dual.py, v3_out.txt, v3b_coef.py, v3b_out.txt, v4_W.py, v4_out.txt, v4b_Wred.py, v4b_out.txt, v5_c1.py, v5_out.txt, v6_D1.py, v6_out.txt
- `check/gapK/` (10): K.md, klib.py, s1_out.txt, s1_table.py, s2_coef.py, s2_out.txt, s3_D1.py, s3_out.txt, s4_const.py, s4_out.txt
- `check/gapM/` (10): M.md, m1_disk.py, m1_out.txt, m2_out.txt, m2_touch.py, m3_end.py, m3_out.txt, m3b_exact.py, m3b_out.txt, mlib.py
- `check/lemAR/` (13): AR.md, a1_lemA.py, a1_out.txt, a2_out.txt, a2_range.py, r1_out.txt, r1_pair.py, r2_out_3.txt, r2_out_4.txt, r2_triple.py, r3_deriv.py, r3_out.txt, rlib.py
- `check/lemDC/` (23): DC.md, dc_lib.py, s1_closed.py, s1_out.txt, s2_limit.py, s2_out.txt, s3_global.py, s3_out.txt, s4_contact.py, s4_out.txt, s5_c1.py, s5_out.txt, s6_lim_out.txt, s6_out.txt, s6_wide.py, s7_euler.py, s7_out.txt, s8_oddb.py, s8_out_4_2561.txt, s8b_fine.py, s8b_out.txt, s8c_max.py, s8c_out.txt
- `check/m4_num/` (55): REPORT.md, agg.py, c3.py, core.py, n10_extra.py, n10_out.txt, n1_constants.py, n1_out.txt, n2_interval.py, n2_out_20_0.02.txt, n2_out_20_0.95.txt, n2_out_3_0.05.txt, n2_out_3_0.5.txt, n2_out_3_0.98.txt, n2_out_4_0.6.txt, n2_out_50_0.5.txt, n2_out_5_0.2.txt, n2_out_8_0.8.txt, n3_out_20_0.95_1280_seg0.txt, n3_out_20_0.95_1280_seg1.txt, n3_out_20_0.95_640_seg0.txt, n3_out_20_0.95_640_seg1.txt, n3_out_3_0.05_1280_seg0.txt, n3_out_3_0.05_640_seg0.txt, n3_out_3_0.1_640_seg0.txt, n3_out_4_0.95_40_seg0.txt, n3_smallb.py, n4_out.txt, n4_smallR.py, n5_k1choice.py, n5_out_3_0.02_2560.txt, n5_out_3_0.05_1280.txt, n5_out_3_0.1_640.txt, n6_misc.py, n6_out_G.txt, n6_out_band.txt, n6_out_c3c.txt, n6_out_kappa.txt, n6_out_l1max.txt, n6_out_t2v.txt, n7_band.py, n7_out.txt, n8_ends.py, n8_out_3_0.5_2560_T0+.txt, n8_out_3_0.5_2560_n0.95.txt, n8_out_3_0.5_40960_T0+.txt, n8_out_4_0.6_2560_T0+.txt, n8_out_5_0.2_2560_T0+.txt, n8_out_7_0.3_40960_n0.95.txt, n9_asym.py, n9_out.txt, scan.py, sweep1_table.txt, t0_identities.py, t1_c3test.py
- `check/m8_parity/` (6): REPORT.md, m8lib.py, s0_time.py, s1_scan.py, s1_summary.py, s2_lemmas.py
- `check/m9_parsec/` (10): REPORT.md, lib9.py, s1_closed.py, s1_out.txt, s2_out.txt, s2_scan.py, s3_model.py, s3_out.txt, s4_c2c3_parity.py, s4_out.txt
- `check/refB/` (14): c2lib.py, c3lib.py, core.py, dbg.py, p1a.py, p1b.py, p2a.py, p3a.py, p3b.py, p4.py, p5.py, p6.py, p7.py, p7b.py
- `check/t0end/` (16): T0.md, c3t.py, d3.py, e2.py, g0.py, head.md, mid.md, mk.py, r12.py, t1.py, t2.py, table1.md, table2.md, tail.md, tail2.md, tc.py
- `check/x1_parity/` (9): PARITY.md, t1_check.py, t1_out.txt, t2_out.txt, t2_scan.py, t2_summary.txt, t3_lemmas.py, t3_out.txt, x1lib.py
- `check/x3_delta/` (17): DELTA.md, d1_nscan.py, d2_endpoint.py, out_d1_3_0.5_1000000.txt, out_d1_3_0.5_2560.txt, out_d1_3_0.5_40960.txt, out_d1_4_0.6_1000000.txt, out_d1_4_0.6_2560.txt, out_d1_4_0.6_40960.txt, out_d1_5_0.2_1000000.txt, out_d1_5_0.2_2560.txt, out_d1_5_0.2_40960.txt, out_d1_8_0.8_1000000.txt, out_d1_8_0.8_2560.txt, out_d1_8_0.8_40960.txt, out_d2.txt, run_d1.sh
- `sections/` (9): abstract.tex, assembly.tex, c1.tex, c2.tex, c3.tex, data.tex, intro.tex, parity.tex, references.tex

파일 수는 아래 "추가" 전에 258, 추가 뒤 264 (MANIFEST.md 와 README.md 포함, SHA256SUMS 제외).


## 추가 (조립 뒤)

- `check/az/`: az.py (Auffinger-Zhou arXiv:2209.03866 의 영온 2RSB 방정식과 T = 0 끝점의 수치 대조, 인자 예: `3,0.5,2560`), lang.py (끝점에서의 t^2 v, 약 100초), lib.py, 두 출력 파일. 원고 서론과 7절이 `az/az.py`, `az/lang.py` 로 인용한다.
- README.md 추가, 원고 (family.pdf, family.tex, sections) 를 Auffinger-Zhou 대조 문단이 들어간 판으로 교체.
- `check/az/az_out.txt` 의 열째 점 (3, 0.25, 16) 은 대조에 쓰지 않는다: lib.py 의 끝점 찾기가 n = 0.99 에서 멈춰 p_b^+ 가 T = 0 근이 아니다. 원고가 말하는 아홉 점은 나머지 아홉이다.
