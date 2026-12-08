# Numerical certificates

Run `./reproduce.sh --checks-only` from the package root. The driver copies the programs and their inputs into a temporary working directory below `build/` before executing them. Python assertions must be enabled. Its fresh transcript is `build/verification.txt`; the recorded run is `certificates/verified.txt`.

| Suite | Quantities checked | Independent checks or controls |
| --- | --- | --- |
| H | Spectral and energies-by-index exponents, ground-state profile, existence threshold, cubic onset | Separate high-precision optimizations, finite displacements and above-ground checks |
| I | Critical-point and maximum pair estimates, profile lower bounds, parameter boundaries | Independent angular quadratures, differential-equation comparisons and failed stronger inequalities |
| K | Global ground-profile contact and variational sign | Alternate real-variable calculation and displaced-input controls |
| O | Fixed-spectrum upper on the energy grid, additional spectral decrement and sixth-order coefficient | Spectral maximization with mpmath, rational bounds on the sixth-order coefficient and strict spectral cost |
| P | Two-band small-displacement constants and fixed-energy weighted pair estimates | Exact tensor comparisons, independent jet regression and overlap tests |
| Q | Three- and four-band fixed-energy lower bounds, upper estimates, finite-step stationary actions | Directed full overlap covers and separate angular calculations, actual failing trial values and perturbed stationarity equations |
| R | Finite-depth upper certificates and the limits of selected upper and lower tests | Alternate integration, joint jet regressions, failing stronger inequalities and a displaced atom with a failing control |

The four legacy tables are regenerated and compared bytewise with the archived tables. The phase-map calculation is replayed and both the archived and regenerated renderings are checked for valid PNG structure and dimensions. The three P/Q/R bound tables and the finite-step stationary-action table are regenerated from the bundled inputs. The main manuscript's six outward endpoints are checked against `R/bounds.csv`. The three continuous comparison numbers are refit numerically in `O/recheck_physics.py`. These continuum fits carry no certified error with respect to the physical variational value.
