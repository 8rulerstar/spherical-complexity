# Reproduce the strengthened gates

[구간산술 인증] Run from this directory with assertions enabled, using Python 3.12 with `python-flint` 0.8 and the precomputed trial proposals. The proof needs the neighboring directories `../lower/exact/`, `../field/`, `../pair/` and `../pair-law/`. For the replay that compares scalar quadrature install NumPy and SciPy as well. Each command uses its own process to isolate the two bivariate Gaussian implementations.

```sh
python3 -B certify.py
python3 -B positive_cert.py
python3 -B recheck.py
python3 -B slab.py
python3 -B slab_recheck.py
python3 -B compare.py
python3 -B compare_float.py
```

[구간산술 인증] The primary whole-slab verifier constructs an exact rational dissection recursively and checks its area. Genuine controls displace the agreement-block shift by .1 and recompute the bound on an overlap with a small negative trial at the original parameters. The certificate checks that the perturbed trial becomes strictly positive. Omitting the quartic term at the indicated point also produces a positive dual value. A positive dual value by itself does not prove an excess in the cap-only problem; a separate feasible witness does at e=.74565 and .7457. The replay uses the supplied panels and independent positive-width enclosures. At .75, the stored-cell witness can be checked with `python3 -B ../pair-law/certify.py`. Its controls displace a shift or move one unit of cell mass. [Feasible cap-only trials](../pair/certificate.csv)

[수치만] Recreating proposals with `python3 -B trials.py` and `python3 -B positive_trials.py` requires NumPy and SciPy. Floating-point trials are not used to accept signs. Recomputed candidate files may have different last digits across BLAS implementations. The sign checks operate directly on the saved decimal parameters with outward rounding.

| Files in this directory | Role |
|---|---|
| `PROOF.md`, `README.md`, `LOG.md` | Theorems, analytic transfer, results, commands, work record |
| `probes.py`, `polynomial.py`, `positive_probe.py` | Floating-point marginal moments, quartic design and positive-margin search |
| `trials.py`, `trials.csv`, `positive_trials.py`, `positive-trials.csv` | Proposal generation and saved parameters |
| `certify.py`, `certificate.log` | Zero-margin slice verification and controls |
| `panels-0.74565.csv`, `panels-0.7457.csv`, `panels-0.74574.csv` | Exact dyadic overlap slices with upper bounds for display |
| `positive_cert.py`, `positive-certificate.log`, `positive-boxes-.09.csv`, `positive-boxes-.09025.csv` | Directed positive-margin proofs and panels at depth .75 |
| `recheck.py`, `recheck.log` | Plackett integral and order-eight generating function, independent slice replay |
| `slab.py`, `slab.log`, `slab-panels.csv` | Two-dimensional rational cover at all energies in [.74564,.74574] |
| `slab_recheck.py`, `slab-recheck.log` | Separate interval replay of that cover |
| `compare.py`, `comparison.csv`, `comparison.log`, `compare_float.py`, `comparison-float.log` | Directed q=.83 brackets and independent entropy quadrature at three depths |
