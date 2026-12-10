# Energy splitting and typical counts in even Ising 2+p mixtures

Byungkun Jang · Addendum 0.1 · 10 December 2026

[Read the four-page draft](split-even.pdf) · [TeX source](split-even.tex) · [Companion manuscript v0.2](https://github.com/8rulerstar/spherical-complexity/tree/v1.5/K/ising-2p-v0.2)

For the hollow Gaussian model at zero margin, the draft claims equality of the typical and annealed local exponents for every fixed even p ≥ 4, 1/2 ≤ c < 1 and 1/2 ≤ e ≤ E_t. The limit in system size precedes the shrinking of the energy window. At p = 4, c = q = 1/2 and e = 0.77, an unrestricted pair violates the usual second-moment test. Restricting the two component energies preserves the first-moment exponent and removes this obstruction.

**Review status.** This computer-assisted draft was derived, written and checked with AI assistance. No independent human expert has reviewed it. It relies on the analytical inputs of version 0.2, including [Theorem T](https://github.com/8rulerstar/spherical-complexity/blob/v1.5/K/ising-2p-v0.2/evidence/theorem-T/THEOREM-T.md), and on floating-point enclosures. It has no formal verification. The earlier manuscript and its labels are unchanged.

## Reading the evidence

- [Main argument](notes/SPLIT-EVEN-REVIEWED.md) and [covariance and window estimates](notes/P2-GAMMA-G4.md) give the restricted pair bound and its use in the probability argument.
- [Small orders](notes/SMALL.md) covers the remaining p = 4 range and p = 6. These supplementary checks were added after the three AI reviews of the [derivation](notes/RV-SPLIT-T.md), [bands](notes/RV-SPLIT-BANDS.md) and [overlap cover](notes/RV-SPLIT-COVER.md). Historical log names in the reviews refer to earlier checks.
- [Critical exponent](notes/RV-CRITICAL.md), [unrestricted bound](notes/FINITE.md), [tail reduction](notes/REDUCTION.md) and [complex disk](notes/S6-COMPACT.md) supply the auxiliary estimates. Excerpts retain their section numbers. The detailed notes are in Korean.

## Replay

Use a Unix-like system with Python 3, NumPy and SciPy. The archived run used Python 3.15.2, NumPy 2.5.5 and SciPy 1.18.1. Keep assertions enabled. The interval code assumes IEEE 754 binary64 arithmetic with gradual underflow. Some programs stop at a one-minute system load of 8 or higher.

```sh
python3 -B replay.py --verify-only
python3 -B replay.py
```

The first command checks SHA-256 hashes. The second also runs all 36 jobs, including the counterexample and a diagnostic grid. The grid is excluded from the proof. Use `--workers 4 --save ../new-logs` for parallel execution and a fresh log directory. Reference output is in `logs/` with filenames formed from the certificate directory, program and arguments. Timing and machine-dependent output can vary. A pass checks the program predicates. It does not validate the analytical argument.

Rebuild the PDF with Tectonic in a separate directory to preserve the archived hashes.

```sh
mkdir -p ../build
SOURCE_DATE_EPOCH=1796860800 FORCE_SOURCE_DATE=1 TZ=UTC tectonic -o ../build split-even.tex
```

Text and notes are licensed under CC BY 4.0. Code is licensed under MIT. See LICENSE and LICENSE-CODE.
