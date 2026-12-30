# The typical number of critical points near the ground state of spherical spin glasses with one inflection

Byungkun Jang · Working draft, version 0.4 · 30 December 2026

[Manuscript](near-ground.pdf) (46 pages) · [TeX](near-ground.tex) · [Programs](check/) · [Reference output](logs/)

This is an unrefereed draft. Version 0.4 adds one reference and clarifies some explanations. Version 0.3 ([release v1.11](https://github.com/8rulerstar/spherical-complexity/tree/v1.11/K/near-ground-v0.3)) added three figures, among them a map of the proofs. Version 0.2 ([release v1.10](https://github.com/8rulerstar/spherical-complexity/tree/v1.10/K/near-ground-v0.2)) changed explanations only. The theorems are those of version 0.1 ([release v1.9](https://github.com/8rulerstar/spherical-complexity/tree/v1.9/K/near-ground-v0.1)).

The results were derived and written with substantial AI assistance (Anthropic Claude). The proofs have been checked only by AI reviewers and by numerical computation. No human expert has reviewed them, and nothing is formally verified. The search for earlier results is not complete, and no claim of priority is made.

## What is claimed

The model is the Gaussian field on the sphere |u|² = N with covariance N ξ(u·v/N), where ξ is a finite mixture normalized by ξ'(1) = 1. The pure quadratic model is excluded. The function φ = (ξ'')^(-1/2) is assumed to be first concave and then convex on [0,1]. This is condition (I).

* **Upper bound (Theorem 1.2(a)).** There are a threshold E_th below the ground state energy E_0 and an explicit function S > 0 on (E_th, E_0) such that, with probability tending to one, the number of critical points near energy E is at most exp(N(S(E) + o(1))).
* **Exact exponent (Theorem 1.2(b)).** If ξ also satisfies a condition (I⁺) on its continuation beyond [0,1], the number of local maxima near energy E is at least exp(N(S(E) - o(1))). So S(E) is the exponent of the typical number, both of local maxima and of all critical points.
* **2+p mixtures (Corollary 1.3).** Both conditions hold for ξ'(t) = λt + (1-λ)t^(p-1) with p ≥ 3 and 0 ≤ λ < p(p-1)/(p(p-1) + 2(p-3)).
* **Comparison with the mean (Theorem 1.4).** S equals the annealed exponent on the replica symmetric branch. It is strictly smaller, and still positive, on the branch with a continuous overlap distribution, under (I⁺).

## What is not new, and what is not claimed

* The formula for S is not new. It is the stationary value of the supersymmetric replica expression of Kent-Dobias and Kurchan (arXiv:2207.06161, formula (58)). The draft proposes a proof that this value is the exponent of the count.
* The strict inequality between the typical and the annealed exponent for 2+p mixtures overlaps with the earlier drafts in this repository, in particular the [spherical manuscript, version 3](../spherical-complexity-v3/). Those drafts do not determine the exponent up to the ground state.
* Nothing is claimed below E_th, for mixtures with several inflections, or for infinite mixtures. Condition (I⁺) can fail when (I) holds, and then only the upper bound is proved.
* Google Scholar and MathSciNet were not searched. Theorem numbers of cited papers follow the arXiv versions.

## Reproduction

Python with NumPy, SciPy and mpmath. The recorded run used Python 3.15.2, NumPy 2.6.0, SciPy 1.18.1 and mpmath 1.3.0 on macOS arm64 and took under a minute.

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -m pip install numpy scipy mpmath   # in a virtual environment
python3 -B replay.py
tectonic --outdir /tmp near-ground.tex   # does not overwrite the PDF listed in SHA256SUMS
~~~

All programs use floating point or uncertified high precision. None of the proofs uses their output.

| Program | What it checks |
|---|---|
| `branch_values.py` | Table 1 and the example in Section 6.5 |
| `branch_scan.py` | A second implementation of Table 1, the interval lengths and the comparison with ∫√ξ'' quoted in the text, and the inequalities of Theorems 1.2 and 1.4 at sampled points of random three-term mixtures (`--full` for more) |
| `figures.py` | Recomputes the data of Figures 1 and 2 and compares them with `figures/` |
| `chain_bound.py` | Covariance formulas of Section 3 on finite vectors, and convergence of the chain bound to S |
| `window.py` | The identities and the window inequality of Section 4 for eleven sample parents. The inequality is sampled, which is not a proof |

Manuscript under [CC BY 4.0](../../LICENSE), code under [MIT](../../LICENSE-CODE). Please cite as an unrefereed draft using the [repository citation file](../../CITATION.cff).
