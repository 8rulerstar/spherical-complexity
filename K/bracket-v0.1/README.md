# Programs for "Bracketing the energy at which the typical number of critical points falls below its mean in mixed spherical spin glasses"

Status: working draft. The proofs and programs were prepared and checked with AI assistance and have not been reviewed by an independent human expert.

| Folder | Content | Rigorous |
|---|---|---|
| `paper/` | `bracket.tex`, `bracket.pdf` | |
| `verify/` | interval-arithmetic certificates for Theorem 1.3 and the other 52 mixtures | yes, given correct interval arithmetic in mpmath |
| `numerics/` | floating point values: selection of mixtures, Table 1 column E_c, Section 7, ground state check | no |

## Run the certificates
Double-click `verify/run.command` (macOS) or `verify/run.bat` (Windows), or run

    python3 -m pip install mpmath==1.3.0
    python3 verify/verify.py

It takes well under a minute on a recent multi-core laptop. Finished mixtures are kept in `verify/results.json` and skipped on the next run; `--fresh` starts again, `--first` checks only the mixture of Theorem 1.3. The exit code is 0 only if everything is verified. `verify/expected_output.txt` is a complete run.

What is checked for each line of `verify/models.json` (all inputs are rational numbers):
1. at `E0`: Sigma > 0, E < E_b, (H2), and Delta(q;E0) < 0 for all q in [-1,1] except 0, where (H3) requires it. Then the rates agree on (0, E0].
2. at `E1`: Sigma > 0, E < E_b, E < E_loc, and a positive lower bound for Phi(E1), computed with the listed b, q, t0. Then the typical rate is smaller at E1, and for larger E < E_b as long as Sigma(E) > 0.

`verify/selftest.py` compares the interval bound with formula (1.4) at random points, compares the directional derivative of Section 6 with finite differences, and contains controls that must be rejected.

## Numerics
Needs numpy, scipy and mpmath. Each program prints its result, stored next to it with the extension `.out`.
- `select_mixtures.py`: 53 mixtures out of a grid of 288 (`selection.out`).
- `threshold_compare.py`: E_F - E_c for seven mixtures.
- `truncated_threshold.py`: E_low, E_c (printed as E_d) and the threshold for typical neighbours (E_tr).
- `ground_state_check.py`: E1 is below the ground state energy for 52 of the 53 mixtures. For 0.6q^2+0.36q^3+0.04q^8 the margin is too small for this method; see the next program.
- `ground_state.py`: upper and lower values for the ground state energy of 0.6q^2+0.36q^3+0.04q^8 (1.5796).
