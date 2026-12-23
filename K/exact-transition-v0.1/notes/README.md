# Proof notes (Korean)

These are the working notes that contain the proofs. They are in Korean. Each note starts with its status (지위), including what the AI reviews found and whether the corrected version was reviewed again. "필수" means a required correction. The notes mention some files that are not part of this release (exploratory programs, logs and notes on work in progress).

| Note | Content | Used for |
|---|---|---|
| PLANT.md, IDENTITY.md | Mean-field equations, notation | all |
| PLANT_ID.md | Conditional first moment at the fixed point equals the replica expression, gradient zero | all |
| CONV.md, SE.md | Convergence of the iteration, finite-step state evolution, spectral gap | existence |
| EXIST.md | Existence of the fixed point under the true law | existence |
| REVEAL.md, COUNT.md | From conditional first moments to the number of critical points | Draft theorem 1, below E_c |
| CERT_PL.md, LOCAL.md | Interval arithmetic for mixture A, argument at E_c | Draft theorem 1, below E_c |
| UPPER_EC.md | Strict inequality above E_c | Draft theorem 1, above E_c |
| MODEL_B.md, GENERAL.md | Mixtures B to F, open sets of mixtures | Draft theorem 1 |
| ABOVE.md | Replica prediction and numerical tests above E_c | motivation |
| VAR_ID.md | Variance identity, formula for c | Draft theorem 2 |
| ABOVE_UP.md, ABOVE_LOW.md, GENERAL_C.md | Second-order expansion, open sets | Draft theorem 2 |
| INTERVAL.md, INTERVAL_UP.md | Equality with the one-step value on an interval. Section 3 of INTERVAL.md is an abandoned plan, kept as a record | Draft theorem 3 |
| CLUSTER.md | Clusters | Draft theorem 4 |

In the notes the mixtures E and F are written (.39, .55, .06; 12) and (.39, .55, .06; 16). Folder names such as `general/m/k12_55_12` (mixture D), `k20_56_14` (C), `k12_55_6` (E) and `k16_55_6` (F) correspond to `code/D`, `code/C`, `code/E` and `code/F`.
