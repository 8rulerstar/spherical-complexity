# The typical number of critical points of spherical spin glasses q^a + c q^b for large b

Byungkun Jang · Research draft, version 0.1 · 1 January 2027

[Manuscript](family.pdf) · [TeX](family.tex) · [Numerical checks](check/) · [File list and run results](MANIFEST.md)

This is an unrefereed draft. The results were derived and written with substantial AI assistance (Anthropic Claude). The proofs have been checked only by AI reviewers and by numerical tests. No human expert has reviewed them, and nothing is formally verified. The search for earlier results is not complete (see below), and no claim of priority is made.

## What is claimed

The model is the Gaussian field on the sphere |u|² = N with covariance N ξ(u·v/N), where ξ(q) = ((1−ρ)/a) q^a + (ρ/b) q^b, with a ≥ 3 and 0 < ρ < 1 fixed.

* **Theorem 1.1.** There is a threshold b∗(a, ρ) such that for every integer b ≥ b∗ for which a and b are not both odd, the conditions (C0)–(C3) of the criterion of the earlier draft on [two-monomial mixtures](../energy-exponent-v0.1/) hold at every point of an explicit open energy interval. The interval has length of order √(log b / b). Its upper end is the energy at which the exponent T vanishes, and its lower end is the energy at which the assumption m < 1/√B of that criterion becomes an equality.
* **Consequence, if that criterion is granted.** For every energy E in the interval, the number of critical points with energy near E is exp(N(T(E) + o(1))) with probability tending to one, and the same holds for local maxima. Here T is the explicit function of the earlier draft and 0 < T(E) < Σ(E), where Σ is the exponent of the mean number. So on this interval the typical number is exponentially smaller than the mean number.
* **The limit b → ∞.** The conditions reduce to three explicit inequalities for functions of one variable.

## What the statement depends on

* The criterion (Proposition 4.1 of the earlier draft) is itself an unrefereed result.
* The proof of that criterion in the earlier draft uses a Kac-Rice lemma and an exclusion of degenerate overlaps that are proved there in outline only. This concerns every case, not only even a and odd b.
* The verification uses identities from the same draft (its Propositions 3.2 and 3.3). Two of them were only reconfirmed numerically for this text.
* One condition, (C1), is reduced to a lemma of Subag on pure models, whose published proof contains a numerical verification by computer.
* For even a and odd b, (C1) is proved by a separate argument (Section 6). It gives a margin of order b⁻² only, has had two rounds of independent AI checking (fewer than the rest), and relies on a part of the criterion that is only outlined in the earlier draft.

## What is not claimed

* The threshold b∗(a, ρ) is not explicit. A rough estimate in our working notes, not in the manuscript, is that the constants of the proof as written would give about 10¹⁰ for (a, ρ) = (3, 1/2). The conditions do fail for some smaller b (examples in Section 7), so some threshold is needed.
* The case in which a and b are both odd is not treated.
* It is not proved that the upper end of the interval is the ground state energy. Numerical comparisons (Section 1 of the manuscript, `check/az/`) are consistent with it.
* The two ends of the interval are not included, and energies beyond the lower end are not treated. Numerically one of the conditions fails there; this is a computation, not a proof, and it says only that the criterion does not apply.
* The formula for T is not claimed as new. In the earlier draft it agreed numerically with the one-step replica formulas of Kent-Dobias and Kurchan (arXiv:2207.06161) at twelve points for five mixtures, and for the present family there is a numerical comparison with those formulas at a few points with large b, and with the one-step action of Kent-Dobias (arXiv:2306.12752) for a = 3, ρ = 0.25 and 0.5, b from 64 to 10⁶. That T is the replica value is not proved, here or there, and the proof does not use it.
* No earlier result with the same statement was found in arXiv (including listings from October 2026 to 1 January 2027), zbMATH Open, Semantic Scholar, OpenAlex, Crossref, Zenodo, theses.fr and GitHub. MathSciNet, Google Scholar, ProQuest and the other thesis databases could not be searched, so the search is not complete.

## Numerical checks

The proof does not depend on computer output, apart from the lemma of Subag mentioned above. The scripts in `check/` compare the identities, limits and inequalities of the manuscript with direct high-precision computations. They are tests, not part of the proof. `check/az/` holds a numerical comparison of the end point T = 0 with the zero-temperature criterion of Auffinger and Zhou (arXiv:2209.03866).

Python 3 with mpmath (some scripts also use NumPy, SciPy or python-flint; see [MANIFEST.md](MANIFEST.md)).

~~~sh
shasum -a 256 -c SHA256SUMS
python3 replay.py     # about a minute: runs 14 of the checks cited in the manuscript
~~~

`replay.py` reports only that each script ran to the end; the scripts print residuals and margins and do not judge them. [MANIFEST.md](MANIFEST.md) maps the script names used in the manuscript to paths and lists the result of running every script outside `check/az/` (one exceeds the 90 second limit used there, and three helper scripts fail, also in their original location). The scripts in `check/az/` were added later and are described at the end of MANIFEST.md; `az/lang.py` takes about 100 seconds. The folder `hunt33` mentioned in Section 7 (working notes that were not rechecked) is not included.

The notes (`*.md`) and the comments in `check/` are working notes in Korean. They include the reports of the AI reviewers.

Manuscript under [CC BY 4.0](../../LICENSE), code under [MIT](../../LICENSE-CODE).
