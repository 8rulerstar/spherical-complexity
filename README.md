# Quenched complexity in spherical and SK spin glasses: two research drafts

Byungkun Jang (장병근)

**Status.** These are research drafts that have not been peer reviewed. AI assistants (OpenAI Codex and Anthropic Claude) were used to derive and check proofs, write the certificates, and assemble the packages. The proofs have so far been checked only with AI assistance; no independent human expert has reviewed them yet. Each manuscript states this in its final section.

| Manuscript | PDF | Source and replay |
|---|---|---|
| A cubic deficit in the quenched complexity of a spherical spin glass (31 pages) | [PDF](K/spherical-complexity-v2/spherical-complexity.pdf) | [folder](K/spherical-complexity-v2/) |
| Typical counts of one-spin-flip stable states in the Gaussian Sherrington-Kirkpatrick model, version 0.5 (39 pages) | [PDF](K/sk-stable-counts-v0.5/sk-stable-counts.pdf) | [folder](K/sk-stable-counts-v0.5/) |
| Replay with separate implementations, and extensions | [report (Korean)](L/REPORT.md) | [folder](L/) |

## Main results

**Spherical mixtures.** For the spherical Gaussian field with covariance $\xi(q)=0.7q^2+0.3q^6$, the typical (quenched) and annealed exponents of the number of critical points at energy $E$ agree up to $E_t=1.5579424386\ldots$. At $E_t+\delta$ their difference is $0.7356148809\ldots\,\delta^3+o(\delta^3)$, for both the lower and the upper typical exponent. On an open interval, local maxima are exponentially numerous with high probability and their typical exponent is strictly below the annealed one. For general $2+p$ mixtures the manuscript identifies when the spectral condition gives separation below the ground-state depth; that parameter boundary coincides with the boundary of the one-step replica-symmetry-breaking ground-state phase.

**SK model.** For one-spin-flip stable states (local maxima on the Ising cube) of the Gaussian SK Hamiltonian, wherever the annealed complexity is positive (and $e>b/2$), the energy-resolved typical exponent equals the annealed one exactly when $2e+V\le2$, where $V$ is the one-site variance under the matching tilt. At zero margin the transition energy $e_c$ lies between $0.6721329756$ and $0.6721329764$, and the deficit at $e_c+\delta$ is $14.4060970328743897\ldots\,\delta^3+o(\delta^3)$. Version 0.5 extends the earlier draft in the repository [gaussian-sk-energy-boundary](https://github.com/8rulerstar/gaussian-sk-energy-boundary); [published-to-v0.5.diff](K/sk-stable-counts-v0.5/published-to-v0.5.diff) records the changes from the public source.

**Extension package L.** Like the manuscripts, it is unrefereed and was produced with AI assistance. It replays the main interval certificates of both manuscripts with implementations that do not use Arb. It extends the matching cubic coefficient for the total count of critical points to $4\le p\le100$ and $c_*(p)<c\le p/(p+1)$, and for $4\le p\le11$ to all of $c_*(p)<c<1$. It shows that for every $p\ge12$ the unconditional pair inequality used in the manuscript fails when $c$ is close enough to 1, so the true coefficient there is open. It also gives intervals of strict separation for local maxima for every fixed $p\ge4$ when $c$ is close to 1. The report is in Korean; the programs and their English README are in [L/](L/).

Extensions of these methods to further mixtures are in preparation and are not part of this release.

## Reproduce

Each manuscript folder has a `reproduce.sh` that verifies file hashes, reruns the certificates and rebuilds the PDF. See [the spherical README](K/spherical-complexity-v2/README.md), [the SK README](K/sk-stable-counts-v0.5/README.md) and [the L README](L/README.md) for requirements. The PDFs were built with Tectonic using `SOURCE_DATE_EPOCH=1796688000 FORCE_SOURCE_DATE=1 TZ=UTC`.

Some evidence notes and logs were written in Korean during the work. Local working-directory prefixes in archived logs were replaced by `<workspace>/`.

## License

Manuscripts, figures and notes: CC BY 4.0 ([LICENSE](LICENSE)). Code: MIT ([LICENSE-CODE](LICENSE-CODE)).

## Citation

See [CITATION.cff](CITATION.cff). Please cite the drafts as unrefereed preprints.
