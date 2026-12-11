# The sharp uniform threshold for the fixed-split pair criterion

Byungkun Jang · Working paper 0.1 · 11 December 2026

[Manuscript](sharp.pdf) · [TeX](sharp.tex) · [Certificate programs](check/) · [Reference runs](logs/)

This unrefereed, computer-assisted draft studies zero-field, zero-margin Gaussian Ising mixtures with distinct indices and a fixed finite set of even orders. AI assistance was used in the derivation, writing, computation and checks. There has been no independent human expert review or formal verification.

## What is claimed

Fix the component energy densities of both replicas at the same first-moment optimizer, using shrinking windows as in Appendix A. The proposed sharp uniform cutoff for the quadratic weight is

**0.488759346942 < c★ < 0.488759346943.**

The exact expression is in Sections 1 and 3. The endpoint itself is included. For a decimal sufficient condition use the upper endpoint of the displayed enclosure.

* For every mixture with c★ ≤ c₂ < 1, the single-state first-moment exponent stays positive on [1/2, E_t]. At every interior nonzero overlap the ordered pair exponent is strictly below twice that exponent.
* For each 0 < c₂ < c★, some finite mixture supported on 2, 4 and a larger even order violates the test at its own E_t. Section 3 also gives an explicit example, with the thermodynamic limit taken at fixed order.
* The cutoff concerns this particular pair test. It does not establish a threshold for typical counts, other splits or dynamics. The [earlier even-order addendum](../ising-2p-even-v0.1/) addresses a different question about typical counts for two-component mixtures.

## Reproduction

Use Python with NumPy, SciPy and SymPy. The recorded run used Python 3.15.2, NumPy 2.5.5, SciPy 1.18.1 and SymPy 1.13.3 on macOS arm64. Run without Python optimization flags. From this folder run the following commands.

~~~sh
python3 -B replay.py --quick
python3 -B replay.py
tectonic sharp.tex
~~~

The quick check verifies the manifest, the reference partition counts, exact coefficient identities, endpoint inequalities, the obstruction and both analytic tails. The full run additionally recomputes all four box covers and takes several minutes. The scripts exit nonzero on failure. Rebuild the PDF after checking the original hashes, as PDF metadata may differ.

In the four partition logs the columns are mode, small-overlap flag, depth, cumulative accepted, cumulative set aside, pending, largest accepted test value and elapsed seconds. Modes 0, 1 and 2 are the lower endpoint, noncritical upper endpoint and critical upper endpoint. In the middle range, internal modes 4 and 3 appear as 1 and 0 above t = 1. Counts can change with trial contacts on other platforms. The final pending count must be zero for each mode. The paper reports 180,782 accepted boxes and 218,102 set aside by feasibility, endpoint selection or the entropy comparison.

The wide run covers [0.49, 1). On [c★, 0.49] the compact run rounds the lower cutoff down. Section 8 separately controls the exact limiting tangency for t ≥ 6.5. The IEEE 754 assumptions and outward enclosures are documented in check/iv.py and check/jet.py. SciPy only selects trial contacts. The backend derives from the earlier even-order certificate. This version compares signs directly in the bivariate CDF to avoid product underflow. The regression covers unequal arguments, while the pair tests use equal arguments.

Manuscript and notes under [CC BY 4.0](../../LICENSE), code under [MIT](../../LICENSE-CODE). Please cite as an unrefereed draft using the [repository citation file](../../CITATION.cff).
