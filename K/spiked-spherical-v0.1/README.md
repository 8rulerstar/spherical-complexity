# Critical points of spiked spherical models

Byungkun Jang · Working draft, version 0.1 · 21 December 2026

[Manuscript](spiked.pdf) · [TeX](spiked.tex) · [Programs](check/) · [Reference output](logs/)

This is an unrefereed draft. The results were derived and written with substantial AI assistance (Anthropic Claude). The proofs have been checked only by AI reviewers and by numerical computation. No human expert has reviewed them, and nothing is formally verified. The literature search does not cover MathSciNet or zbMATH, and no claim of priority is made.

## What is claimed

The model is Gaussian polynomial noise on the sphere plus a polynomial signal in the overlap with a fixed unit vector. The draft studies the number of critical points at overlap m and energy E for a typical sample.

* **The expected count is too large (Section 2).** For all finite mixtures, conditioning on the noise at the signal gives an upper bound for the typical count. It is strictly below the exponent of the expected count for every m ≠ 0 off an explicit curve. In the cubic spiked tensor model with signal strength 3/2 there is a window around (m, E) = (1/2, 0) where the expected number is exponentially large while a typical sample has none.
* **The replica value as a conditional first moment (Section 3).** For the spiked pure p-spin model, p ≥ 3, a stationary point of the replica symmetric functional of Ros, Ben Arous, Biroli and Cammarota (arXiv:1804.02686) gives, under a positivity condition, a critical point with the same value of the exponent conditional on finitely many noise data.
* **Upper bound at small overlap (Sections 4 to 6).** For the same spiked pure p-spin model, p ≥ 3, and small m ≠ 0, the number of critical points with overlap near m and energy near E is, with probability at least 1 - exp(-cN), at most exp(N(Ψ + ε)) for every ε > 0, in windows that shrink with ε. Here Ψ is the replica symmetric value at the stationary point with q close to m². The threshold on m is uniform for the signal strength and E in a compact set.

## What is not claimed

* No matching lower bound is proved.
* The range of m in the last result is not explicit.
* It is not proved that Ψ is below the exponent of the expected count, or below the bound of Section 2, at small m. In floating point the differences are tiny: at p = 3, (m, r, E) = (.05, 1.5, 1.2), Ψ is about 7.5e-9 below the exponent of the expected count and about 5.2e-11 below the bound of Section 2. Since the threshold on m is not explicit, it is not known whether this point lies in the range of the theorem.
* The phenomenon "many expected, typically none" is not new. Auffinger and Ben Arous (arXiv:1110.5872, Corollary 4.1) proved an instance without a signal.

## Reproduction

Python with NumPy, SciPy, SymPy and mpmath. The recorded run used Python 3.13.5, NumPy 2.1.3, SciPy 1.15.3, SymPy 1.13.3 and mpmath 1.3.0 on macOS arm64.

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -B replay.py --quick
python3 -B replay.py
tectonic spiked.tex
~~~

The full replay took under a minute on the recorded machine. It recomputes the numbers quoted in the text and exits nonzero on a mismatch. The proofs are by hand. Only two items support statements in the paper beyond illustration: `limit_check.py` checks by exact algebra the comparison with the formula in the literature (Section 3), and `traps.py` checks with interval arithmetic the example in Appendix A. Everything else is floating point.

| Program | Statement in the text |
|---|---|
| `proofcheck.py` | Example in Section 1 and covariance checks for Section 2 |
| `limit_check.py` | Agreement with (13), (14) of arXiv:1804.02686 |
| `gapsize.py` | Size of the gain at small m (Section 1) |
| `limit_grid.py`, `counter.py`, `iterate.py` | Section 7 |
| `traps.py`, `maxima.py`, `jlm.py` | Appendix A (`maxima.py` lists further examples) |
| `slice.py`, `replica.py` | Appendix B |

`core2.py`, `field.py`, `spiked.py` and `tower.py` are modules used by the programs above. `replay.log` records a full run. Section 7 also mentions independently written programs. They are not included.

Manuscript and notes under [CC BY 4.0](../../LICENSE), code under [MIT](../../LICENSE-CODE). Please cite as an unrefereed draft using the [repository citation file](../../CITATION.cff).
