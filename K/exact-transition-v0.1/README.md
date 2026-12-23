# Draft results on the exact transition energy in some mixed spherical spin glasses

Byungkun Jang · Research draft, version 0.1 · 23 December 2026

[Manuscript](exact.pdf) · [TeX](exact.tex) · [Proof notes, in Korean](notes/) · [Certificates](code/) · [Replay logs so far](logs/)

**This is an unrefereed draft.** The results were derived, written and checked with AI assistance (Anthropic Claude, OpenAI Codex). No human expert has reviewed the proofs. The manuscript states the results and the structure of the proofs. The proofs themselves are working notes in Korean.

## What is claimed

The subject is the number of critical points of a mixed spherical spin glass at a given energy E: its typical value compared with its mean, on the exponential scale.

1. **Transition.** For six explicit mixtures of degrees 2, 3 and k, the typical exponent equals the annealed one for 0 < E < E_c and is strictly smaller for E above E_c (in the bulk range, while the annealed exponent is positive). E_c is a zero of an explicit function obtained from a branch of the one-step replica expression. Above the ground state energy the second statement is trivial. Computer assisted. Example: E_c = 1.5722852148 (within 1e-9) for 0.6q² + 0.36q³ + 0.04q⁸.
2. **Second order.** Under listed conditions, the typical exponent at E_c + d is Σ(E_c + d) - c d² + o(d²) with an explicit c.
3. **Interval.** Under the same conditions, on some interval above E_c the typical exponent equals the one-step replica value on the branch that starts at E_c.
4. **Clusters.** Under the same conditions, a smoothed volume of near-critical points around a typical critical point changes its behaviour at E_c, which suggests the onset of clustering.

## What is not claimed

* Items 2 to 4 are conditional for every explicit mixture. Some nondegeneracy conditions have been checked only in floating point.
* The length of the interval in item 3 is not known and may be very small.
* E = E_c itself is not treated. There is no theorem for all mixtures and none for the whole range up to the ground state energy. Work on a longer range is in progress and has gaps.
* The replica formula is known in physics. The search of the literature was not exhaustive.

## Reproduction

The recorded run used Python 3.13.5, NumPy 2.1.3, SciPy 1.15.3, mpmath 1.3.0, PyTorch 2.14.0 and Numba 0.61.0. The certificates also use the sibling folder [bracket-v0.1](../bracket-v0.1/).

~~~sh
shasum -a 256 -c SHA256SUMS
python3 replay.py              # all steps except the long one
python3 replay.py --full       # everything
python3 check/formula.py       # numbers of Table 1 from formula (1.2), floating point
tectonic exact.tex
~~~

`replay.py` recomputes the certificates and checks that the energy pieces fit together. Finished steps are skipped on the next run unless a program or input has changed. Letters A to F select mixtures.

**Replay status at publication (23 December 2026).** All certificate steps passed for the six mixtures in the working folder from which this release was prepared. A complete replay of the release copy was still running when this version was published. At that time only the steps `chain`, `start`, `phi`, `pair` and `near` of mixture A had finished, all successfully. Their logs are in `logs/`. The remaining logs will be added when the run ends, whatever the outcome.

| Step | Statement checked |
|---|---|
| `start` | Theorem 1.1 of the bracket draft at the first energy |
| `lower` | Pieces from the first energy to just below E_c (long) |
| `near` | From there past E_c |
| `pair` | Conditions above E_c up to an energy E1 |
| `phi` | Theorem 1.2 of the bracket draft at E1, which covers all larger energies |

The certificates assume that the relative error of the logarithm of the C library is below 1e-14. They have been run on one machine only (macOS, arm64). `numerics/` contains the floating point programs behind the notes. They are included for inspection, are not part of the replay and may need files that are not included.

Manuscript and notes under [CC BY 4.0](../../LICENSE), code under [MIT](../../LICENSE-CODE).
