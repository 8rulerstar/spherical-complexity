# Finite-temperature trials at 0.760 and 0.762

[구간산술 인증] The following strict upper bounds apply to the limiting upper exponential rate of the whole shell above the indicated energy, including its stable subset. Each trial upper-bounds the pressure by Talagrand's variational formula. Subtract the energy times its listed inverse temperature.

|energy|inverse temperature|three breakpoints|physical cumulative masses before the top|upper bound|
|---:|---:|---|---|---:|
|0.760|5.24|0.4124, 0.7530, 0.9345|0.2703, 0.7974, 1.6115|0.025540003434|
|0.762|7.12|0.4478, 0.7980, 0.9615|0.2934, 0.8763, 1.8941|0.013549071800|

On the terminal plateau use physical mass equal to the inverse temperature. Over the three earlier intervals with masses \(c_j\) and right endpoints \(q_j\), start with \(f_b(x)=\log(2\cosh bx)/b\) at \(q_3\) and recursively apply \(f\mapsto c_j^{-1}\log E\exp c_j f(x+\sqrt{q_j-q_{j-1}}Z)\). Subtract \(\sum_j c_j(q_j^2-q_{j-1}^2)/4\), add \(b(1-q_3)^2/4\), and multiply by \(b\) to obtain the trial pressure. The exact terminal-plateau computation appears in [LOW_T.md](LOW_T.md).

[구간산술 인증] Run from this directory with python-flint installed.

```sh
python3 -B point_cert.py
```

The calculation uses the enclosed Gaussian half-line recursion and tail estimates in [shell_trial.py](../endpoint/shell_trial.py). Two meshes and truncation orders enclose each trial. On the fine mesh the function checking the asserted upper also receives an erroneously decreased upper. The entire integral interval lies above the erroneous bound at each energy. Parameters, raw lower and upper trial bounds are in [point-bounds.csv](point-bounds.csv) and [point-cert.log](point-cert.log).

[수치만] An independent Gauss-Hermite and cubic-spline implementation evaluates the same trial with a different quadrature and found the rounded parameters by sequential quadratic optimization. Reproduce with SciPy and NumPy.

```sh
python3 -B thermal_opt.py
python3 -B thermal_check.py
```

The numerical cross-check includes all three constants in the action and the final plateau before each recursion. The recurrence uses even and linear spatial boundary conditions and controls the outermost Gaussian tail by grid and quadrature refinement. These floating-point checks provide independent agreement only. They play no role in the directed bounds. The endpoint estimates concern upper bounds and do not prove that stable states occur at either energy.
