# Quenched complexity in spherical, spiked, SK and Ising 2+p spin glasses: research drafts and certificates

Byungkun Jang (장병근)

**Status.** These are research drafts that have not been peer reviewed. AI assistants (OpenAI Codex and Anthropic Claude) were used to derive and check proofs, write the certificates, and assemble the packages. The proofs have so far been checked only with AI assistance; no independent human expert has reviewed them yet. See the individual manuscripts for scope and dependencies.

| Manuscript | PDF | Source and replay |
|---|---|---|
| Cubic and sixth-order deficits in the quenched complexity of a spherical spin glass, version 3 (44 pages) | [PDF](K/spherical-complexity-v3/spherical-complexity.pdf) | [folder](K/spherical-complexity-v3/) |
| Version 2 of the spherical manuscript, superseded by version 3 and kept for reference (31 pages) | [PDF](K/spherical-complexity-v2/spherical-complexity.pdf) | [folder](K/spherical-complexity-v2/) |
| Typical counts of one-spin-flip stable states in the Gaussian Sherrington-Kirkpatrick model, version 0.5 (39 pages) | [PDF](K/sk-stable-counts-v0.5/sk-stable-counts.pdf) | [folder](K/sk-stable-counts-v0.5/) |
| One-spin-flip stable states of Ising 2+p spin glasses: annealed counts, a spectral criterion and the quenched transition, version 0.2 (34 pages) | [PDF](K/ising-2p-v0.2/ising-2p.pdf) | [folder](K/ising-2p-v0.2/) |
| Energy splitting and typical counts in even Ising 2+p mixtures, addendum 0.1 to version 0.2 (4 pages) | [PDF](K/ising-2p-even-v0.1/split-even.pdf) | [folder](K/ising-2p-even-v0.1/) |
| Energy splitting at signed overlaps in Ising 2+p mixtures, signed-overlap addendum 0.1 (6 pages) | [PDF](K/ising-2p-signed-v0.1/signed.pdf) | [folder](K/ising-2p-signed-v0.1/) |
| Critical points of spiked spherical models: the expected count is too large, and the replica value is an upper bound at small overlap, version 0.1 (20 pages) | [PDF](K/spiked-spherical-v0.1/spiked.pdf) | [folder](K/spiked-spherical-v0.1/) |
| The sharp uniform threshold for the fixed-split pair criterion, working paper 0.1 (14 pages) | [PDF](K/ising-even-sharp-v0.1/sharp.pdf) | [folder](K/ising-even-sharp-v0.1/) |
| Version 0.1 of the Ising 2+p manuscript, superseded by version 0.2 and kept for reference (23 pages) | [PDF](K/ising-2p-v0.1/ising-2p.pdf) | [folder](K/ising-2p-v0.1/) |
| Draft results on the exact transition energy for the typical number of critical points in some mixed spherical spin glasses, version 0.1 (7 pages; proofs in Korean notes) | [PDF](K/exact-transition-v0.1/exact.pdf) | [folder](K/exact-transition-v0.1/) |
| Bracketing the energy at which the typical number of critical points falls below its mean in mixed spherical spin glasses, version 0.1 (13 pages) | [PDF](K/bracket-v0.1/paper/bracket.pdf) | [folder](K/bracket-v0.1/) |
| The typical number of critical points near the ground state of spherical spin glasses with one inflection, version 0.4 (46 pages) | [PDF](K/near-ground-v0.4/near-ground.pdf) | [folder](K/near-ground-v0.4/) |
| The typical number of critical points near the ground state of some mixed spherical spin glasses: a computer-assisted proof of a replica formula, version 0.1 (14 pages) | [PDF](K/energy-exponent-v0.1/energy-exponent.pdf) | [folder](K/energy-exponent-v0.1/) |
| Replay with separate implementations, and extensions | [report (Korean)](L/REPORT.md) | [folder](L/) |

## Main results

**Spherical mixtures.** For the spherical Gaussian field with covariance $\xi(q)=0.7q^2+0.3q^6$, the typical (quenched) and annealed exponents of the number of critical points at energy $E$ agree for $0\le E\le E_t=1.5579424386\ldots$. At $E_t+\delta$ their difference is $0.7356148809\ldots\,\delta^3+o(\delta^3)$, for both the lower and the upper typical exponent. On an open interval, local maxima are exponentially numerous with high probability and both their lower and upper typical exponents are strictly below the annealed one. For general $2+p$ mixtures the manuscript identifies when the spectral condition gives separation below the ground-state depth; that parameter boundary coincides with the boundary of the one-step replica-symmetry-breaking ground-state phase. Version 3 adds a sixth-order result. Conditioning on the quadratic spectrum gives an intermediate upper bound $U$; the manuscript proves $S_+<U$ for every $E_t<E\le P$, where $P=1.6871511348\ldots$ is the ground-state depth, and $U-S_\pm=1.8035109984\ldots\,\delta^6+o(\delta^6)$. Both typical exponents vanish at $P$. It also gives certified intervals containing both typical exponents at $E=1.60$, $1.63$ and $1.66$; at $1.60$ the interval is $[0.060835217058539,\,0.060835709548552]$.

**Transition at a positive overlap in spherical mixtures.** For mixtures in which the transition is not detected at overlap zero, the bracketing draft proposes two criteria, one for typical $=$ annealed and one for typical $<$ annealed, and verifies them with interval arithmetic for 53 mixtures. The follow-up draft claims, for six mixtures $c_2q^2+c_3q^3+c_kq^k$, a single transition energy $E_c$: typical $=$ annealed for $0<E<E_c$ and typical $<$ annealed above it, for $E<E_b$ with $\Sigma(E)>0$ (this is trivial above the ground state energy). For $0.6q^2+0.36q^3+0.04q^8$ it is $1.5722852148$ up to $10^{-9}$. Under listed conditions, some of which have been checked only in floating point, it also claims that the typical exponent is $\Sigma(E)-c(E-E_c)^2$ to second order, that it equals the one-step replica value (on the branch that starts at $E_c$) on some interval above $E_c$ of unknown length, and that a smoothed volume of near-critical points changes its behaviour at $E_c$, which suggests the onset of clustering. The proofs are working notes in Korean and have been checked only by AI assistants.

**Near the ground state of spherical mixtures.** For finite mixtures for which $(\xi'')^{-1/2}$ is first concave and then convex on $[0,1]$, the draft proposes a proof that the typical number of critical points at energy $E$ in an interval ending at the ground state is at most $e^{N(S(E)+o(1))}$, with an explicit $S>0$. Under a further condition on $\xi$ beyond $[0,1]$, it proposes a matching lower bound for local maxima. Both conditions hold for $\xi'(t)=\lambda t+(1-\lambda)t^{p-1}$ with $p\ge3$ and $0\le\lambda<p(p-1)/(p(p-1)+2(p-3))$. The formula for $S$ is that of Kent-Dobias and Kurchan (arXiv:2207.06161). The proofs do not use computer output. They were derived and checked with AI assistance only, and the search for earlier results is not complete.

**Near the ground state, two-monomial mixtures.** For eleven mixtures of two monomials, such as $t^4+0.15t^{40}$ and $t^3+0.2t^{20}$ up to a factor, the draft proposes a computer-assisted proof that at every fixed energy $E$ in a short explicit interval ending at the ground state energy the typical number of critical points is $e^{N(T(E)+o(1))}$, with $T$ explicit, positive and strictly below the annealed exponent. The formula for $T$ is the one-step replica formula of Kent-Dobias and Kurchan (arXiv:2207.06161). The proof depends on interval arithmetic. It was derived and checked with AI assistance only, and the search for earlier results is not complete.

**Spiked spherical models.** The draft counts critical points at a given overlap $m$ with a planted signal and a given energy $E$. For finite mixtures, conditioning on the noise at the signal gives an upper bound for the exponent of the typical count that is strictly below that of the expected count for every $m\ne0$ off an explicit curve; in the cubic spiked tensor model with signal strength $3/2$ there is a window around $(m,E)=(1/2,0)$ where the expected number is exponentially large while a typical sample has none. For the spiked pure $p$-spin model with $p\ge3$, the replica symmetric value of Ros, Ben Arous, Biroli and Cammarota (arXiv:1804.02686) is identified, under a positivity condition, with a conditional first-moment exponent, and the draft gives a proof, not yet checked by a human expert, that it is an upper bound for the typical exponent at small nonzero overlap. No matching lower bound is proved, the range of $m$ is not explicit, and at small $m$ the improvement over the expected count is not proved and is tiny in floating point. This draft is unrefereed, was written with substantial AI assistance, and has had no human expert review.

**SK model.** For one-spin-flip stable states (local maxima on the Ising cube) of the Gaussian SK Hamiltonian, wherever the annealed complexity is positive (and $e>b/2$), the energy-resolved typical exponent equals the annealed one exactly when $2e+V\le2$, where $V$ is the one-site variance under the matching tilt. At zero margin the transition energy $e_c$ lies between $0.6721329756$ and $0.6721329764$, and the deficit at $e_c+\delta$ is $14.4060970328743897\ldots\,\delta^3+o(\delta^3)$. Version 0.5 extends the earlier draft in the repository [gaussian-sk-energy-boundary](https://github.com/8rulerstar/gaussian-sk-energy-boundary); [published-to-v0.5.diff](K/sk-stable-counts-v0.5/published-to-v0.5.diff) records the changes from the public source.

**Ising 2+p mixtures.** For the Ising model with $\xi(q)=(cq^2+(1-c)q^p)/2$, conditioning on the two component energies gives the annealed exponent $\Sigma_b(e)$ of one-spin-flip stable states as a two-variable formula, and conditioning on the quadratic spectrum gives an upper bound $U_b(e)$ with $U_b<\Sigma_b$ exactly when an explicit quantity $D_b(e)$ is positive; the threshold $E_t$ is defined by $D=0$. At $(c,p)=(0.9,4)$ an interval-arithmetic certificate of the pair condition gives typical $=$ annealed on $[0.20919365,E_t)$ (at $E_t$ itself only in outline), with $E_t\in[0.6754108874297086,\,0.6754108874297574]$, and typical $<$ annealed on $(E_t,e_+)$. For every $p\ge3$ and $c$ close enough to $1$, $E_t$ is the transition point near $E_t$ (citing the SK certificates at $c=1$); for $p=4$ and $e\ge1/2$ this is certified for every $c\in[569/1024,1)$ (the part $c<9/16$ awaits an independent code review). Version 0.2 adds two results. At $(0.9,3)$, with a second moment restricted to a spectral event and new interval certificates, typical $=$ annealed for $e<E_t$ and typical $<$ annealed for $e>E_t$, for energies between $0.2615$ and $e_r\approx0.6985$. Just above $E_t$, for every $p\ge3$ with $\Sigma_0(E_t)>0$, the deficit $\Sigma_0-\bar s$ is at least $K(e-E_t)^3$ to leading order with $K=D'(E_t)^3/(6V_y(E_t)^3)$ (proof); for even $p\ge4$ and odd $p\ge5$ the matching upper bound is given in outline. The statements typical $=$ annealed use a convergence rate of the pair covariance that is checked only numerically. Each statement carries a status label (manuscript Section 1).

**Ising 2+p addendum 0.1.** The zero-margin addendum restricts the component energies in the second moment. It claims equality of typical and annealed local exponents for every fixed even p ≥ 4, 1/2 ≤ c < 1 and 1/2 ≤ e ≤ E_t. It includes a certified obstruction to the unrestricted pair test, supplementary covariance estimates and interval certificates. It remains an unrefereed computer-assisted draft.

**Signed overlaps.** The signed-overlap addendum treats odd p ≥ 5. Together with the even-order draft, it claims equality of the typical and annealed local exponents at zero margin for every fixed integer p ≥ 4, 1/2 ≤ c < 1 and 1/2 ≤ e ≤ E_t. This is an unrefereed computer-assisted result. See the [review record](K/ising-2p-signed-v0.1/REVIEW.txt) for checks and dependencies.

**Fixed-split pair criterion.** For fixed finite even Gaussian Ising mixtures at zero margin, the new draft proposes a sharp uniform cutoff c★ ≈ 0.48875934694214 for the quadratic weight in the identical optimal energy-split pair test. It includes the endpoint and gives counterexamples below it. This is a criterion for a pair exponent, with no claim of a sharp threshold for typical counts. See the [proof and replay](K/ising-even-sharp-v0.1/).

**Extension package L.** Like the manuscripts, it is unrefereed and was produced with AI assistance. It replays, with implementations that do not use Arb, the middle-overlap endpoint pair certificate of the SK manuscript (near $e=0.758$) and three core certificates of version 2 of the spherical manuscript. It does not replay the SK transition interval or cubic coefficient, nor the results new in version 3. It extends the matching cubic coefficient for the total count of critical points to $4\le p\le100$ and $c_*(p)<c\le p/(p+1)$, and for $4\le p\le11$ to all of $c_*(p)<c<1$. It shows that for every $p\ge12$ the unconditional pair inequality used in version 2 of the spherical manuscript fails when $c$ is close enough to 1, so the true coefficient there is open. It also gives intervals of strict separation for local maxima for every fixed $p\ge4$ when $c$ is close to 1. The report is in Korean; the programs and their English README are in [L/](L/).

Extensions beyond the results stated above are in preparation and are not part of this release.

## Reproduce

The [draft on two-monomial mixtures](K/energy-exponent-v0.1/) uses `python3 replay.py` (under a minute; add `--full` to repeat the whole interval computation, about 17 minutes on 8 cores).

The [draft on energies near the ground state](K/near-ground-v0.4/) uses `python3 -B replay.py` (5 numerical checks, not used in the proofs).

The [spiked spherical draft](K/spiked-spherical-v0.1/) uses `python3 -B replay.py` (20 checks, mostly of numbers quoted in the text; the proofs, derived with AI assistance, do not use them).

The [exact transition draft](K/exact-transition-v0.1/) uses `python3 replay.py` (add `--full` for the long part). The [bracketing draft](K/bracket-v0.1/) uses `python3 verify/verify.py`.

The [signed-overlap addendum](K/ising-2p-signed-v0.1/README.txt) includes 43 replay jobs and two separate diagnostics.

The [even-order addendum](K/ising-2p-even-v0.1/README.md) uses `python3 -B replay.py` for its 36 jobs.

The [sharp pair criterion](K/ising-even-sharp-v0.1/) uses `python3 -B replay.py`.

Each of the three original main manuscript folders has a `reproduce.sh` that verifies file hashes, reruns the certificate checks listed in its README and rebuilds the PDF. See [the spherical README](K/spherical-complexity-v3/README.md), [the SK README](K/sk-stable-counts-v0.5/README.md), [the Ising 2+p README](K/ising-2p-v0.2/README.md) and [the L README](L/README.md) for requirements. The three main manuscript PDFs were built with Tectonic using `SOURCE_DATE_EPOCH=1796688000 FORCE_SOURCE_DATE=1 TZ=UTC` (the Ising 2+p PDF with `SOURCE_DATE_EPOCH=1796774400`).

Some evidence notes and logs were written in Korean during the work. Local working-directory prefixes in archived logs were replaced by `<workspace>/`.

## License

Manuscripts, figures and notes: CC BY 4.0 ([LICENSE](LICENSE)). Code: MIT ([LICENSE-CODE](LICENSE-CODE)).

## Citation

See [CITATION.cff](CITATION.cff). Please cite the drafts as unrefereed preprints.
