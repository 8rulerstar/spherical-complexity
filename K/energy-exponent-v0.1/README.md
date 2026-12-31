# The typical number of critical points near the ground state of some mixed spherical spin glasses: a computer-assisted proof of a replica formula

Byungkun Jang · Research draft, version 0.1 · 31 December 2026

[Manuscript](energy-exponent.pdf) · [TeX](energy-exponent.tex) · [Certificate programs](cert/) · [Recorded output](logs/)

This is an unrefereed draft. The results were derived and written with substantial AI assistance (Anthropic Claude). The proofs and programs have been checked only by AI reviewers and by numerical tests. No human expert has reviewed them, and nothing is formally verified. The search for earlier results is not complete, and no claim of priority is made.

## What is claimed

The model is the Gaussian field on the sphere |u|² = N with covariance N ξ(u·v/N), where ξ is one of eleven mixtures of two monomials, for example ξ ∝ t⁴ + 0.15 t⁴⁰ or t³ + 0.2 t²⁰ (Table 1 of the manuscript).

* **Exponent (Theorem 1.1).** For every fixed energy E in an explicit interval ending at the ground state energy, the number of critical points with energy near E is exp(N(T(E) + o(1))) with probability tending to one. The same holds for local maxima. T is explicit.
* **Comparison with the mean.** 0 < T(E) < Σ(E), where Σ(E) is the exponent of the mean number.
* **Ground state.** The right end of the interval is the ground state energy.

## What is not new, and what is not claimed

* The formula for T is not new. It is the one-step replica formula of Kent-Dobias and Kurchan (arXiv:2207.06161, formulas (40) and (50)). The draft proposes a proof that this value is the exponent of the typical number for the listed mixtures.
* This is not a general theorem. It covers eleven mixtures and a short energy interval next to the ground state (length 0.002 to 0.014 in units where ξ'(1) = 1). Energies below the interval, where saddles are predicted to dominate, are not treated.
* The mixtures do not satisfy the condition of the earlier draft on [energies near the ground state](../near-ground-v0.4/).
* Google Scholar and MathSciNet were not searched.

## Reproduction

Python 3 with python-flint, NumPy, SciPy and mpmath.

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -m pip install python-flint numpy scipy mpmath   # in a virtual environment
python3 replay.py          # under a minute: checks the recorded intervals, re-proves a random sample
python3 replay.py --full   # re-proves all intervals, about 17 minutes on 8 cores
~~~

The default mode trusts the recorded output (compare it with SHA256SUMS first), except for two intervals per mixture that it proves again. Only `--full` repeats the whole computation. It stops counting intervals once the zero of T is passed, so its counts can be smaller by one than those in Table 2.

Unlike in the draft on energies near the ground state, the proof **does** depend on computer output: the inequalities (C0)–(C3) are verified by ball arithmetic with 220 bits.

| Program | What it does |
|---|---|
| `cert/cert_yi_all.py` | Covers the interval of p for one mixture and calls the certificate for each piece |
| `cert/cert_yi.py`, `cert_y.py`, `cert_x3.py`, `cert_x2.py`, `cert_x.py` | The certificate |
| `cert/gs.py` | Ground state data at the zero of T |
| `cert/cert_yi_test.py`, `cert/u12_ref.py` | Random tests of the bounds against direct evaluation (not part of the proof) |
| `check/identities.py` | Sections 2 and 3 against the definition of the exponents (not part of the proof) |
| `check/table.py` | Table 1 |
| `check/replica.py` | Comparison with formulas (40) and (50) of arXiv:2207.06161 at twelve points (not part of the proof) |
| `check/tests.py` | Runs the random tests, the test with a shifted T, and tests with deliberately altered code. Output: `logs/tests.log` (not part of the proof) |

Comments and messages in `cert/` are in Korean. In the notation there, X0–X2 and Y3 are (C0)–(C3) of the manuscript.

Manuscript under [CC BY 4.0](../../LICENSE), code under [MIT](../../LICENSE-CODE).
