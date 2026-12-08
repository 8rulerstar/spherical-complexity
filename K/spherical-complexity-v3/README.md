# Cubic and sixth-order deficits in the quenched complexity of a spherical spin glass

Research draft, version 3, 8 December 2026. It has not been peer reviewed; see the status section at the end of the manuscript. Author: Byungkun Jang. The English manuscript and the code use the full sphere and energy per spin. The local volume limit precedes shrinking the energy window. The contact expansion takes the energy to the transition only after those two limits.

## Reproduce the paper

From this directory, run

```sh
./reproduce.sh
```

Use a Python interpreter with the versions in `requirements.txt`, or set `PYTHON` to its path. If a package is missing, the shell script creates a virtual environment under `build/` and installs the listed dependencies. For an offline run, supply an environment with those packages already installed. The archived PDF used Tectonic 0.17.0 with its populated v33 default bundle cache. Set `TECTONIC_CACHE_DIR` to a copy of that cache or set `TECTONIC_BUNDLE` to a local bundle. Without a populated cache, set `S_TECTONIC_DOWNLOAD=1` to let Tectonic fetch its default bundle into `build/tex-cache` for the first build. All fonts in the reference PDF come from TeX. Its byte-identical rebuild requires a matching engine and bundle. The alternate pdflatex backend compares two builds under that engine. It can have different bytes from the distributed Tectonic PDF.

```sh
./reproduce.sh --checks-only
./reproduce.sh --pdf-only
shasum -a 256 -c SHA256SUMS
```

The default run checks the complete archive inventory, runs the numerical certificate suites in temporary copies, and computes the principal table again. It compiles the article twice in separate directories, compares the PDF bytes and, with Tectonic, compares them with the archived PDF. The runner writes its products to `build/`. To vary the number of concurrent numerical suites set `S_REPLAY_JOBS`. Scratch space and a Python environment are required, and for the PDF build either a populated Tectonic cache, network access with `S_TECTONIC_DOWNLOAD=1`, or TeX Live with `S_TEX_ENGINE=pdflatex`; no other research directory is required.

## Evidence by result

| Statement or comparison | Analytic argument | Reproducible calculation |
|---|---|---|
| Spectral separation criterion, cubic loss, representative ground depth | Main text, Sections 2 to 5 and Appendix A | `checks/H`, `checks/I`, `checks/K` |
| Strict loss below the spectral upper bound and its sixth-order lower coefficient, zero at the ground depth | `sections/sixth-upper.tex` | `checks/O/edge_cert.py`, `checks/O/edge_rational.py`, `checks/O/spectral_grid.py` |
| Matching sixth-order bound for the local lower exponent | `sections/sixth-lower.tex` | `checks/P/onset_checks.py`, `checks/P/field_check.py`, `checks/Q/audit_check.py` |
| Certified bounds for all critical points at 1.60, 1.63 and 1.66 | `sections/fixed-depths.tex` | `checks/Q/lower_cert.py`, `checks/Q/lower_independent.py`, `checks/R/upper_cert.py`, `checks/R/upper_independent.py`, `checks/R/bounds.csv` |
| Finite stationary values and continuous KDK numerical reference | Replica comparison in Section 9 | `checks/Q/physical_cert.py`, `checks/O/recheck_physics.py`, `checks/O/comparison.csv` |
| Limits of projected scalar/gradient tests and angular-shell second moments | `sections/open.tex`, `supplement/Q/`, `supplement/R/` | `checks/R/displaced.py`, `checks/R/lower_barrier.py`, `checks/R/lower_projected.py`, `checks/R/wider_band.py` |

The two-band construction at onset reveals one pure tensor restriction and uses a different, narrower band to distribute angular mass. The discrete trials at the three fixed energies and the replica approximations serve distinct purposes. The continuous KDK action has no certified discretization error. A stationary value lying in a certified interval does not identify a fixed-energy complexity.

The lower estimate linear in the distance below the ground depth and the proposed three-component family classification are stated conditionally. Neither enters the proof of the main all-index theorem. The proof uses probability arguments as well as interval checks; rerunning the arithmetic does not establish their probabilistic hypotheses. No external referee or human expert has reviewed this work.

The inventory is `SHA256SUMS`. The archived numerical transcript is `certificates/verified.txt`. The primary-source notes are in `sources/README.md`. The manuscript states the use of AI tools in its final status section.
