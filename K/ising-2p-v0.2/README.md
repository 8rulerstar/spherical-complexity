# One-spin-flip stable states of Ising 2+p spin glasses, version 0.2

Byungkun Jang

**Status.** Research draft, not peer reviewed. AI assistants (OpenAI Codex and Anthropic Claude) were used to derive and check proofs, write the certificates and assemble the package. Every review mentioned here is an independent review by an AI system; no human expert has reviewed any part of this work. Each statement in the manuscript carries one of the labels below.

| Label | Meaning |
|---|---|
| [Proof] | Argument complete in the working notes, one independent AI review passed with no remaining required correction. No human check. One exception (manuscript Section 10.2), which applies to every result built on the pair exponent (Theorems T, T_Omega, N, 8.1, 6.6 and Corollary 6.2): the uniform O(1/N) convergence Gamma_N(q) -> Gamma(q) used for the pair exponent is checked only numerically. (Version 0.1 listed a second exception, d/dq Psi_b(0) = 0 for odd p; its proof has since been reviewed analytically.) |
| [Proof outline] | Key steps written, but some step is a sketch, rests on an unproved input, or has not been reviewed. |
| [Certificate] | Inequality checked over continuous parameter sets with outward-rounded interval arithmetic. "[Certificate] (code review pending)" marks certificates whose code has not yet had an independent review. |
| [Numerical only] | Floating-point evaluation, not interval certified. |

The observable is the number of local maxima (one-spin-flip stable states) of H = H_2 + H_p on the Ising cube, with covariance xi(q) = (c q^2 + (1-c) q^p)/2, localized to an energy window. As in the SK manuscript, the volume limit precedes the shrinking-window limit.

## What changed since version 0.1

- New Section 9, cubic deficit above E_t. Theorem 9.4 (all p >= 3, assuming Sigma_0(E_t) > 0): liminf (Sigma_0 - s_upper)/d^3 >= K = D'(E_t)^3/(6 V_y(E_t)^3), d = e - E_t [Proof]. Theorems 9.5 (even p >= 4) and 9.8 (odd p >= 5): under hypotheses (H1)-(H3), respectively (H1), (H2), (H3+), (H3-), the matching upper bound in outline, so that lim (Sigma_0 - s)/d^3 = K would follow [Proof outline; GOE and spectral steps cited from the SK manuscript; the reasons for the label are stated after each theorem]. Corollary 9.9: the hypotheses hold for p = 4 and every c in [569/1024, 1) [Proof + Certificate; c < 9/16 code review pending]; the resulting exact coefficient is [Proof outline]. For p = 3 only the lower bound is proved; a one-step replica (Landau) computation made in this project predicts the larger coefficient K/(1-m*) there [Numerical only, physics]. For even p the same computation agrees with K to the five decimals printed.
- (c,p) = (0.9,3), Theorem 6.6: within energies [fl(0.2615), e_r], where e_r = e(tau_t + 0.05) is about 0.6985 (only e_r <= 0.69851 is certified), typical = annealed holds for e < E_t and fails for e > E_t, with E_t in [0.6813437317601765, 0.6813437317601978] [Proof + Certificate]. The corner and the 787 gap boxes left open in version 0.1 are closed by a new certificate with an analytic q^2 coefficient (Proposition 6.5). The gap (e_-, fl(0.2615)) is not covered, so the theorem does not say that the transition point e_* equals E_t.
- Theorem 8.1 (p = 4, e >= 1/2): range extended from c in [9/16, 1) to c in [569/1024, 1). The new part rests on certificate runs whose code has not yet been independently reviewed; margins there are very small (2.4e-13). Runs for p = 6 and p = 5 are in progress and are not used.
- The caveat "checked only numerically" on d/dq Psi(0) = 0 (Lemma Q1) is removed: an independent analytic review found no required correction. The proof relies on the smoothness detail G4, as the rest of Theorem T does.
- Corrections recorded at review (manuscript end of Section 4): the admissibility condition of the dual bound in Theorem T_Omega, and two wording recommendations for the proof of Lemma Q1.
- References added: Subag (Ann. Probab. 2017, arXiv:1504.02251) and Pei (Zenodo, doi:10.5281/zenodo.24396139), as earlier computer-assisted verification of second-moment inequalities.
- Prior-work check for the version 0.2 results: in progress. arXiv, OpenAlex, zbMATH, Zenodo and GitHub were searched on 10 December 2026; MathSciNet and Google Scholar were not checked.

## Results and status

| Result | Status | Location and evidence |
|---|---|---|
| Exact finite-N field decomposition; annealed exponent Sigma_b(e) at fixed energy (Theorem 2.4) | [Proof] | [annealed.tex](sections/annealed.tex); [evidence/annealed/PROOF.md](evidence/annealed/PROOF.md) |
| Spectral upper bound U_b, U_b < Sigma_b iff D_b > 0, typical < annealed when D > 0 and Sigma > 0 | [Proof] | [spectral.tex](sections/spectral.tex); [evidence/spectral/PROOF-v2.md](evidence/spectral/PROOF-v2.md) |
| Pair exponent; second-moment theorems T and T_Omega | [Proof]; the Gamma_N -> Gamma rate is checked numerically only (Section 10.2) | [pairs.tex](sections/pairs.tex); [evidence/theorem-T/](evidence/theorem-T/) |
| (c,p) = (0.9,4): pair condition for 0.20919365 <= e <= E_t, E_t in [0.6754108874297086, 0.6754108874297574] | [Certificate] | [certificates.tex](sections/certificates.tex); [evidence/certify-even/](evidence/certify-even/) |
| (0.9,4): typical = annealed on [0.20919365, E_t), typical < annealed on (E_t, e_+) | [Proof] + [Certificate]; the endpoint e = E_t is [Proof outline] | Corollary 6.2 |
| (0.9,3): partial pair condition (version 0.1, Proposition 6.3) | [Certificate]; its open parts are closed in version 0.2 | [certificates.tex](sections/certificates.tex); [evidence/odd-p-trunc/](evidence/odd-p-trunc/) |
| (0.9,3): corner certificate (Proposition 6.5) and transition theorem (Theorem 6.6) | [Proof] + [Certificate] | [certificates.tex](sections/certificates.tex); [evidence/new/p3-transition/](evidence/new/p3-transition/) |
| Theorem N: c near 1, every p >= 3 | [Proof], cites the SK certificates at c = 1; Gamma_N -> Gamma rate checked numerically only | [near-one.tex](sections/near-one.tex); [evidence/c-near-1/](evidence/c-near-1/) |
| Even p refinement (E_t included, whole range above E_t with Sigma > 0) | [Proof outline] | [near-one.tex](sections/near-one.tex); [evidence/general-even/THEOREM-EVEN.md](evidence/general-even/THEOREM-EVEN.md) |
| Above E_t: truncated second moment cannot reach U; reduction theorem for odd p | [Proof outline]; hypothesis (R2) fails numerically | [above.tex](sections/above.tex) |
| Numerical map of c_0(p) for p = 4, 5, 6; dynamics | [Numerical only] | [near-one.tex](sections/near-one.tex), [remarks.tex](sections/remarks.tex) |
| p = 4, e >= 1/2: the conclusions of Theorem N (except analyticity of E_t in c and the limit E_t(c) -> e_c) hold for every c in [569/1024, 1) (Theorem 8.1) | [Certificate] + [Proof]; for c in [569/1024, 9/16): [Certificate] (code review pending) + [Proof] | [explicit-c.tex](sections/explicit-c.tex); [evidence/explicit-c/](evidence/explicit-c/), [evidence/new/explicit-c2/](evidence/new/explicit-c2/) |
| Cubic deficit, lower bound liminf >= K for all p >= 3 if Sigma_0(E_t) > 0 (Theorem 9.4) | [Proof] | [cubic.tex](sections/cubic.tex); [evidence/new/cubic-proof/](evidence/new/cubic-proof/) |
| Matching upper bound under (H1)-(H3) (Theorems 9.5, 9.8), exact coefficient K (Corollary 9.6) | [Proof outline] | [cubic.tex](sections/cubic.tex); [evidence/new/cubic-proof/](evidence/new/cubic-proof/) |
| Hypotheses (H1)-(H3) for p = 4, c in [569/1024, 1) (Corollary 9.9) | [Proof] + [Certificate]; c < 9/16 code review pending; the exact coefficient there is [Proof outline] | [cubic.tex](sections/cubic.tex) |
| Values of K(c,p); comparison with a 1RSB Landau expansion | [Numerical only] | [spectral.tex](sections/spectral.tex), [cubic.tex](sections/cubic.tex); [evidence/new/prior-1210/](evidence/new/prior-1210/) |

Known limitations are listed in Section 10.2 of the manuscript.

## Known issues

These were found in reviews on 10 December 2026. The programs and notes from version 0.1 in `evidence/` are left unchanged, so that every archived log remains the output of the archived code.

1. `evidence/odd-p-trunc/calc/cont/cf3.py`: lines 102 (FAIL) and 108 (too many splits) end with a bare `raise SystemExit`, so the exit code is 0, and line 72 skips an energy strip whose lower bound for Sigma is not positive. Neither the exit code nor the DONE line shows success; the strip lines must be counted. No FAIL, too-many or skip line occurs in any archived cf3 log (review in `evidence/new/p3-transition/review/s9/`). The new runs at (0.9,3) are checked with `evidence/new/p3-transition/calc/check_strips.py`. Intended fix: `raise SystemExit(1)` and count a skip as a failure.
2. `evidence/certify-even/calc/tm.py`, line 107 (and the copies `evidence/explicit-c/calc/tm.py`, `evidence/new/explicit-c2/calc/tm.py`): the tail constant of the series for the bivariate normal Phi_2 uses floating-point powers with a relative margin 1.000001 instead of outward-rounded operations. `evidence/new/p3-transition/calc/tm_ivtail.py` is an outward-rounded version; with it the corner certificate at (0.9,3) gives the same result (`logs/kTM_main_ivtail.log`). The other certificates built on tm.py were not rerun with it.
3. `evidence/new/p3-transition/calc/kTM.py`, line 195: `A0*A0` is a floating-point product whose rounding direction is not controlled, so the lower bound for B can be one unit in the last place too large. The verdict uses only the sign of the bound (1/2) D_hi B_lo, and B_lo is about 0.73, so the verdict cannot change (reading of the code; not rerun). Intended fix: `IV(A0).sqr()`.
4. `evidence/theorem-T/THEOREM-T.md`, line 263: the admissibility condition of the dual bound should read "with the energies (gate) fixed, the quadratic form in (t, k_a) is negative definite, i.e. 1 - 2 tau Var(k_a | x) > 0 and P_tt positive definite". Read literally, the line asks for 1 - 4 tau > 0, which is stronger than what the proof uses and than what the code checks. The manuscript states the corrected condition (Section 4); the reason is in `evidence/new/p3-transition/RIGOR.md`, Section 10.1.
5. Decimal endpoints passed to the programs are float64 values: fl(0.2615) = 0.2615 + 1.0e-17 and fl(0.68) = 0.68 + 4.9e-17. The manuscript writes the certified ranges with fl(.).
6. The explicit-c2 logs `evidence/new/explicit-c2/logs/p4_near_l1.log`, `p4_near_l2.log` and `p4_far_l1.log` have no `sign` field in their headers. They were produced by the programs before a patch that added a sign parameter for odd p; that earlier version is not archived (`EXPLICIT-C2.md`, Section 2, item 6). So these three logs are not direct output of the archived code. The notes state that the even-p path is unchanged by the patch; this was not checked independently.
7. The code reviews in `evidence/new/p3-transition/review/kTM/` and `review/s9/` consist of scripts and logs only; their conclusion (no required correction) is recorded only in `evidence/new/p3-transition/NOTES.md`, line 258, and in Section 8.3 and 9.2 of that note.
8. The coverage check `check_cover_c2.py 4 569/1024 9/16` for the p = 4 extension is reported in `evidence/new/explicit-c2/EXPLICIT-C2.md` but its output was not archived; the coverage was rechecked by reading the log headers.
9. The near logs of the p = 4 extension (`evidence/new/explicit-c2/logs/p4_near_l1.log`, `p4_near_l2.log`) print e(tau_L) <= 0.502276 (p4_near_l1.log line 16), above 1/2. This is the enclosure over the whole c-box (certnear_c.py lines 139-140); `taurange.py` lines 13-21 assert e(tau_L) <= 1/2 on each of 64 sub-boxes and e is increasing in tau. Checked by reading the code, not by rerunning; the near logs come from the pre-patch code (item 6). The upper end e(tau_top) >= 853/1024 > sqrt(log 2) is enforced at `certnear_c.py` lines 28 and 113-114.

## Reproduction

From the package directory run

```sh
./reproduce.sh
```

The launcher checks the SHA-256 manifest, reruns the short computations on a temporary copy of `evidence/`, compares each output with its archived log after removing timing fields, checks the archived logs of the long certificate runs for completion and failure markers, and typesets the article into `build/`. Use `--checks-only` to skip typesetting, `--list` to see every job with its running time, and `--run NAME` to rerun one job and compare it with its archived log, including the long certificates (minutes to hours each); the comparison ignores timing fields, Python warning lines and progress lines. Only the archived log is checked for three long jobs whose exact commands were not recorded (cert-094-far-low, cert-093-hump, c0-map-p4) and for the eight interrupted explicit-c runs (explicit-c-far-a to -b2). In a rerun on 9-10 December 2026, all other long jobs reproduced their archived logs. The version 0.2 runs in `evidence/new/` are not part of `reproduce.py`. Set `PYTHON` to select an interpreter, and `PYTHON_MP` for the four mpmath/sympy jobs if they need a different one; if numpy, scipy, mpmath and sympy are missing, a virtual environment is created in `build/venv` from `requirements.txt` (network access needed). Tectonic or pdfLaTeX is needed to typeset. Jobs run one at a time with BLAS limited to one thread.

Interpreters used for the archived logs: the interval certificates and floating-point scans were run with CPython 3.13 and numpy 2.5.5, scipy 1.18.1 (some earlier runs used another environment whose exact versions were not recorded; see the notes). The 50-digit and symbolic computations (`cubic_coef.py`, `cubic_closed.py`, `cubic_dKdc.py`, `v4_check.py`) were run with mpmath 1.3.0 and sympy 1.13.3 under numpy 2.1.3. The interval arithmetic assumes correctly rounded float64 operations without fused multiply-add; this was checked on arm64 with numpy 2.5.5.

## Contents

- `ising-2p.tex`, `sections/`: the manuscript. `ising-2p.pdf`: the typeset version.
- `evidence/`: the snapshot of version 0.1 (9 December 2026, about 16:45 KST) of the working notes, programs and logs, unchanged, with the folder layout of the research directory so that relative imports work. Notes and some logs are in Korean. Local path prefixes were replaced by placeholders such as `<evidence>/` and `<workspace>/`; in programs they were replaced by paths relative to the file.
- `evidence/new/`: the files cited for version 0.2 (10 December 2026): `cubic-proof/` (Section 9), `p3-transition/` (Section 6.3, with its review records), `explicit-c2/` (Theorem 8.1 extension), `prior-1210/` (prior-work and physics checks), `review-q1/` (Lemma Q1 review checks) and `V02-TODO.md`. Local path prefixes were replaced by placeholders (`<evidence>` is this package's `evidence/`, `<workspace>` the research directory, `<venv>`, `<scratchpad>`, `<spherical-complexity>`). These programs are not wired into `reproduce.py` and their imports point to the research directory; the archived logs are the record. Some review records in `p3-transition/review/` are scripts and logs only; the review conclusions are summarized in the notes they reviewed.
- `evidence/reviews/`: the independent AI review reports referred to in the version 0.1 parts of the manuscript.
- `certificates/`: outputs of nine of the short reruns, made while preparing version 0.1. `reproduce.sh` writes fresh outputs of all short reruns to `build/certificates/`.
- `reproduce.py`, `reproduce.sh`, `requirements.txt`, `SHA256SUMS`.

## Relation to the SK manuscript

At c = 1 the model is the Gaussian SK model of "Typical counts of one-spin-flip stable states in the Gaussian Sherrington-Kirkpatrick model", version 0.5, an unrefereed AI-assisted research draft, in the repository `spherical-complexity` (folder `K/sk-stable-counts-v0.5`). Theorem N uses its interval certificates as inputs, and Theorems 9.5 and 9.8 cite the GOE and spectral steps of its cubic-deficit argument.
