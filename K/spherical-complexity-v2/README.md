# A cubic deficit in the quenched complexity of a spherical spin glass

Research manuscript and reproducibility package by **Byungkun Jang**. The model has covariance \(N[cq^2+(1-c)q^p]\) on the sphere of radius \(\sqrt N\). At the representative mixture \(p=6,\ c=0.7\), the manuscript identifies the leading loss of typical critical-point complexity at its positive-energy transition. The limiting statement concerns both the lower and the upper local exponents, taking \(N\to\infty\) before shrinking the energy window. [Manuscript source](spherical-complexity.tex)

## Reproduce the manuscript and certificates

From the package root run

~~~sh
./reproduce.sh
~~~

The script checks the archived hashes, runs the mathematical checks with assertions enabled, and builds the PDF. Its two principal outputs are `build/verification.txt` and `build/spherical-complexity.pdf`. Checks that write intermediate tables run on working copies. The archived manuscript source, certificate programs and results retain their original bytes. [Archived verification transcript](certificates/verified.txt)

To replay the checks without typesetting the paper, run

~~~sh
./reproduce.sh --checks-only
~~~

To check the archived files against the shipped SHA-256 manifest, run

~~~sh
shasum -a 256 -c SHA256SUMS
~~~

The calculations were tested with **CPython 3.15.2**, **python-flint 0.9.0**, **NumPy 2.5.5**, **SciPy 1.18.1** and **mpmath 1.4.1**. Figure generation uses **Matplotlib 3.11.2**. To select an existing interpreter set `PYTHON=/path/to/python` when running the script. If dependencies are absent, the script creates a local virtual environment under `build/` and installs its pinned packages. Dependency installation requires network access or a local package cache.

The paper uses `amsart`, `amssymb`, `graphicx`, `url` and `hyperref`. The full build also requires a LaTeX engine with these packages. The phase figure is supplied in `figures/`. The Python checks use the models, equations and constants shipped in this package. [Reproduction appendix](sections/reproduction.tex)

## From the main results to the evidence

The named sections contain the probability arguments. The interval programs establish the finite inequalities invoked in those arguments. The independent numerical programs evaluate the same quantities through a different representation. Details of the overlap variable, the limiting values at its endpoints, and the changed-threshold controls are in the [certification appendix](sections/certificates.tex).

| Statement in the manuscript | Proof | Computation |
|---|---|---|
| Ground depth compared with the spectral threshold for general \(2+p\) | [Spectral bound](sections/spectral.tex), [parameter region](sections/phase.tex) | [Finite-degree interval cover](checks/I/phase/certify.py), [independent stationarity and Parisi calculation](checks/I/phase/independent.py), [maximum threshold ODE](checks/I/phase/check_ode.py) |
| Exact cubic deficit for all critical points at \(p=6,c=.7\) | [Two-point formula](sections/pairs.tex), [weighted counts and angular profile](sections/weighted.tex) | [All-overlap contact certificate](checks/I/pairs/contact.py), [energy displacement](checks/H/edge/limits.py), [angular-profile quadrature](checks/I/quenched/smear_check.py) |
| Local maximum equality, strict separation and positive counts | [Pair bounds and persistence](sections/pairs.tex), [weighted counts](sections/weighted.tex) | [Equality branch](checks/I/pairs/maxima_branch.py), [positive-count interval](checks/I/pairs/positive_range.py), [spectral endpoints](checks/I/maxima/certify.py), [independent branch calculation](checks/I/pairs/branch_independent.py) |
| Lower and upper bounds at energies \(1.60,1.63,1.66\) | [Spectral upper](sections/spectral.tex), [weighted lower](sections/weighted.tex) | [Upper enclosures](checks/H/numbers/certify.py), [direct upper integration](checks/H/numbers/independent.py), [lower certificates and quadrature](checks/I/quenched/direct_check.py), [independent pair covariance](checks/I/pairs/independent.py) |
| Ground depth and windows with guaranteed critical points | [Ground energy](sections/phase.tex), [existence argument](sections/existence.tex) | [Directed ground calculation](checks/H/ground/certify_ground.py), [independent ground calculation](checks/H/ground/independent_ground.py), [index fractions](checks/H/existence/indices.py) |

The archive includes the complete TeX sections in `sections/`, the bibliography in [references.tex](references.tex), and the archived programs in `checks/H/` and `checks/I/`. The source index links to the primary publications. The manuscript ends with a statement on the status of the draft and the use of AI tools.

## Revision checks

[Ground-profile proof](sections/ground-variation.tex) establishes the global variational inequality on the whole open interval between the join and the endpoint. The [Arb certificate](checks/K/ground_variation.py) verifies a negative upper envelope with 76 covering boxes and an explicit counterexample to a strengthened envelope. The [independent quadrature](checks/K/ground_independent.py) solves both stationarity equations and evaluates the endpoint limits. Run both directly with `python3 -B checks/K/verify.py`.

The [parameter criterion](sections/phase.tex) derives its envelope derivative by a two-sided variational comparison and treats every degree from 17 onward by elementary inequalities. The [two-point bound](sections/pairs.tex) tracks the polynomial cutoff even for unequal marks. The [weighted counts](sections/weighted.tex) use a coefficient change of variables for global derivative marks and give the fixed-partition error estimates. The [one-point section](sections/spectral.tex) proves the polynomial count bound by perturbing isolated complex roots. At energies 1.60 and 1.63 the typical maxima exponent equals the annealed exponent. Its strict separation through the ground depth is on the interval from the maxima onset (excluded) to the ground depth (included). The higher endpoint 1.689663718285871469… is the upper zero of the annealed maxima profile.
