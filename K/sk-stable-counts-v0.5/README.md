# Local complexity of stable configurations in the Gaussian SK model

This is an English research draft for review. Its observable is the number of one-spin-flip stable configurations in the full Ising cube, localized to an energy window. The volume limit precedes the shrinking-window limit. The paper keeps the upper and lower local exponents separate at fixed energy.

| Scope | Location and evidence |
|---|---|
| Previously public annealed phase and strict upper bound | Theorem on the energy-margin map in the main TeX file. The public upper bound subtracts a term of fourth order at onset. |
| Cubic deficit for both local exponents | Proof in [cubic.tex](sections/cubic.tex). The leading coefficient is 14.406097032874389756…. The proof includes the moment-repaired spectral density, Fourier estimates for local densities, finite-partition Haar integration, Gram perturbation and compact covers. |
| Positive lower count through 0.7578 | Proof and interval inputs in [bounds-physics.tex](sections/bounds-physics.tex). The variance-cap contact near 0.74564467728127 applies to the specified restricted count. The translated lower bounds cover the higher energies. |
| Strict improvement over the one-direction upper bound | Common-band theorem in [cubic.tex](sections/cubic.tex). Excess pairs for the optimizing direction law obstruct its direct second moment. The common-band argument supplies the strict upper inequality. |
| Physical stationary values | [bounds-physics.tex](sections/bounds-physics.tex) compares the DCL one-step and correlated RS expansions. The fourth coefficient 25.34496282288393… belongs to the two physical branches. The comparison at 0.763 tests these stationary values as formulas for the discrete count. The certified lower bound 0.76307316 for the ground depth comes from a martingale construction. |

## Reproduction

From the unpacked directory run

```sh
./reproduce.sh
```

The launcher checks the SHA-256 manifest, runs the selected mathematical suites on a temporary copy and typesets the article. Output goes to `build/sk-stable-counts.pdf` and `build/certificates/`. To regenerate the extended translated-direction cover from its seeds, run

```sh
./reproduce.sh --deep
```

Use `--checks-only` to omit typesetting. Set `PYTHON` to select a Python environment. Dependencies are in `requirements.txt`. When a dependency is missing the launcher installs them in a package-local virtual environment. Tectonic or pdfLaTeX is needed to typeset. Tectonic can reuse an existing bundle via `TECTONIC_CACHE_DIR`. Dependency installation and an uncached TeX bundle may require a network connection.

The archived execution logs are in [certificates](certificates/). The default run covers the contact point and its independent subdivision, scalar and common-band spectral tests, the fixed-depth entrance and endpoint, the direction-law counterexample, the martingale bound, and the two physical expansions. The extended run also re-creates the full 109-slab endpoint ledger. The historical supporting scripts, analytic notes, other interval ledgers and parameters are supplied under `evidence/`. The runner names every program it invokes in [replay_calculations.py](replay_calculations.py). Archived exploratory runs are distinct from the selected suites.

The independent checks in [taper.py](evidence/K/taper.py) use different quadratures and a changed moment correction. [depths.py](evidence/K/depths.py) independently integrates the tilted densities at 0.75, 0.758 and 0.7578. It checks the five intervals against the manuscript, repeats the test at increased lower thresholds, and detects the gap produced by deleting a linking interval.

## Source comparison

[published-to-v0.5.diff](published-to-v0.5.diff) reconstructs the changed TeX source and its five section files from the public main file in commit `b816abe28096de249f007644f4642bcb7ca2a646`. Its original SHA-256 is `1b7ccef626c9bc7d414e1a100d1e4f78490d54f452d322e23c28442bc2ef69cc`. The public phase figure is supplied alongside the TeX. [Public source tree](https://github.com/8rulerstar/gaussian-sk-energy-boundary/tree/b816abe28096de249f007644f4642bcb7ca2a646/stable-counts)

The earlier strict upper is already present in commit `c0387b8fb2f24bbf0aa8b237af122e1589005be2`, equation labelled `eq:outside-deficit`. The additional material follows the E paper addendum, E spectral and field calculations, F direction-law analysis and G physical comparisons. The public manuscript's author field is retained for author review.
