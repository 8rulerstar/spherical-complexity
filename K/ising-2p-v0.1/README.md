# One-spin-flip stable states of Ising 2+p spin glasses, version 0.1

Byungkun Jang

**Status.** Research draft, not peer reviewed. AI assistants (OpenAI Codex and Anthropic Claude) were used to derive and check proofs, write the certificates and assemble the package. The proofs have so far been checked only with AI assistance; no independent human expert has reviewed them. Each statement in the manuscript carries one of the labels below.

| Label | Meaning |
|---|---|
| [Proof] | Argument complete in the working notes, one independent AI review passed with no remaining required correction. No human check. Exceptions (manuscript Section 9.2), which apply to every result built on the pair exponent (Theorems T, T_Omega, N, 8.1 and Corollary 6.2): for odd p, the step d/dq Psi_b(0) = 0 of the pair exponent was checked by the review only numerically; the uniform O(1/N) convergence Gamma_N(q) -> Gamma(q) used for the pair exponent is checked only numerically. |
| [Proof outline] | Key steps written, but some step is a sketch, rests on an unproved input, or has not been reviewed. |
| [Certificate] | Inequality checked over continuous parameter sets with outward-rounded interval arithmetic. |
| [Numerical only] | Floating-point evaluation, not interval certified. |

The observable is the number of local maxima (one-spin-flip stable states) of H = H_2 + H_p on the Ising cube, with covariance xi(q) = (c q^2 + (1-c) q^p)/2, localized to an energy window. As in the SK manuscript, the volume limit precedes the shrinking-window limit.

| Result | Status | Location and evidence |
|---|---|---|
| Exact finite-N field decomposition; annealed exponent Sigma_b(e) at fixed energy (Theorem 2.4) | [Proof] | [annealed.tex](sections/annealed.tex); [evidence/annealed/PROOF.md](evidence/annealed/PROOF.md) |
| Spectral upper bound U_b, U_b < Sigma_b iff D_b > 0, typical < annealed when D > 0 and Sigma > 0 | [Proof] | [spectral.tex](sections/spectral.tex); [evidence/spectral/PROOF-v2.md](evidence/spectral/PROOF-v2.md) |
| Cubic deficit coefficient K(c,p) = D'(E_t)^3/(6 V_y^3); exactness for even p | [Proof outline]; values [Numerical only] | [spectral.tex](sections/spectral.tex); [evidence/quenched-above/CUBIC-DEFICIT.md](evidence/quenched-above/CUBIC-DEFICIT.md) |
| Pair exponent; second-moment theorems T and T_Omega | [Proof]; odd p: one step reviewed numerically only; all p: the Gamma_N -> Gamma rate is checked numerically only (Section 9.2) | [pairs.tex](sections/pairs.tex); [evidence/theorem-T/](evidence/theorem-T/) |
| (c,p) = (0.9,4): pair condition for 0.20919365 <= e <= E_t, E_t in [0.6754108874297086, 0.6754108874297574] | [Certificate] | [certificates.tex](sections/certificates.tex); [evidence/certify-even/](evidence/certify-even/) |
| (0.9,4): typical = annealed on [0.20919365, E_t], typical < annealed on (E_t, e_+) | [Proof] + [Certificate] | Corollary 6.2 |
| Theorem N: c near 1, every p >= 3 | [Proof], cites the SK certificates at c = 1; odd p: one step reviewed numerically only; all p: Gamma_N -> Gamma rate checked numerically only (Section 9.2) | [near-one.tex](sections/near-one.tex); [evidence/c-near-1/](evidence/c-near-1/) |
| Even p refinement (E_t included, whole range above E_t with Sigma > 0) | [Proof outline] | [near-one.tex](sections/near-one.tex); [evidence/general-even/THEOREM-EVEN.md](evidence/general-even/THEOREM-EVEN.md) |
| (0.9,3): partial pair condition with the spectral restriction | [Certificate], open corner and 787 gap boxes | [certificates.tex](sections/certificates.tex); [evidence/odd-p-trunc/](evidence/odd-p-trunc/) |
| Above E_t: truncated second moment cannot reach U; reduction theorem for odd p | [Proof outline]; hypothesis (R2) fails numerically | [above.tex](sections/above.tex) |
| Numerical map of c_0(p) for p = 4, 5, 6; dynamics | [Numerical only] | [near-one.tex](sections/near-one.tex), [remarks.tex](sections/remarks.tex) |
| p = 4, e >= 1/2: the conclusions of Theorem N (except analyticity of E_t in c and the limit E_t(c) -> e_c) hold for every c in [9/16, 1) (Theorem 8.1) | [Certificate] + [Proof] | [explicit-c.tex](sections/explicit-c.tex); [evidence/explicit-c/](evidence/explicit-c/) |

Known limitations are listed in Section 9.2 of the manuscript.

## Reproduction

From the package directory run

```sh
./reproduce.sh
```

The launcher checks the SHA-256 manifest, reruns the short computations on a temporary copy of `evidence/`, compares each output with its archived log after removing timing fields, checks the archived logs of the long certificate runs for completion and failure markers, and typesets the article into `build/`. Use `--checks-only` to skip typesetting, `--list` to see every job with its running time, and `--run NAME` to rerun one job and compare it with its archived log, including the long certificates (minutes to hours each); the comparison ignores timing fields, Python warning lines and progress lines. Only the archived log is checked for three long jobs whose exact commands were not recorded (cert-094-far-low, cert-093-hump, c0-map-p4) and for the eight interrupted explicit-c runs (explicit-c-far-a to -b2). In a rerun on 9-10 December 2026, all other long jobs reproduced their archived logs. Set `PYTHON` to select an interpreter, and `PYTHON_MP` for the four mpmath/sympy jobs if they need a different one; if numpy, scipy, mpmath and sympy are missing, a virtual environment is created in `build/venv` from `requirements.txt` (network access needed). Tectonic or pdfLaTeX is needed to typeset. Jobs run one at a time with BLAS limited to one thread.

Interpreters used for the archived logs: the interval certificates and floating-point scans were run with CPython 3.13 and numpy 2.5.5, scipy 1.18.1 (some earlier runs used another environment whose exact versions were not recorded; see the notes). The 50-digit and symbolic computations (`cubic_coef.py`, `cubic_closed.py`, `cubic_dKdc.py`, `v4_check.py`) were run with mpmath 1.3.0 and sympy 1.13.3 under numpy 2.1.3. The interval arithmetic assumes correctly rounded float64 operations without fused multiply-add; this was checked on arm64 with numpy 2.5.5.

## Contents

- `ising-2p.tex`, `sections/`: the manuscript. `ising-2p.pdf`: the typeset version.
- `evidence/`: a snapshot (9 December 2026, about 16:45 KST) of the working notes, programs and logs, with the folder layout of the research directory so that relative imports work. Notes and some logs are in Korean. Local path prefixes were replaced by placeholders such as `<evidence>/` and `<workspace>/`; in programs they were replaced by paths relative to the file.
- `evidence/reviews/`: the independent AI review reports referred to in the manuscript.
- `certificates/`: outputs of nine of the short reruns, made while preparing this version. `reproduce.sh` writes fresh outputs of all short reruns to `build/certificates/`.
- `reproduce.py`, `reproduce.sh`, `requirements.txt`, `SHA256SUMS`.

## Relation to the SK manuscript

At c = 1 the model is the Gaussian SK model of "Typical counts of one-spin-flip stable states in the Gaussian Sherrington-Kirkpatrick model", version 0.5, in the repository `spherical-complexity` (folder `K/sk-stable-counts-v0.5`). Theorem N uses its interval certificates as inputs.
