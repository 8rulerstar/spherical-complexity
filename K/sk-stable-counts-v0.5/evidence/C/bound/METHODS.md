# A spectral upper bound with an auxiliary energy

[증명] The model is the full Ising cube with hollow Gaussian SK couplings and zero hard margin. Write Z_n(e,ε) for the number of configurations with all aligned fields nonnegative and energy per spin in the open interval (e−ε,e+ε). Define the averaged local upper exponent as lim_{ε↓0} limsup_n n⁻¹ E log(1+Z_n(e,ε)). The corresponding probability upper statement means that, for every fixed positive slack, the limsup in n of the probability of exceeding the bound plus slack tends to zero as ε tends to zero.

## Statement

[증명] Choose an auxiliary energy u on the correlated branch. In detail, t+s=2u, s=φ(t)/Φ(t), V=1−2us, λ=u−s, Σ(u)=log(2Φ(t))+s²/2−u², θ=u+√(u²−1+V), and δ(u)=θ+1/θ−2. Assume 2u+V>2, so θ>1. Then both local upper exponents at the target e are bounded above by

    max{0, Σ(u)+2λ(u)(u−e)−δ(u)²/4}.

[증명] This is valid for each fixed auxiliary energy. Taking its infimum is safe for both assertions by choosing one fixed trial within any specified positive slack of the infimum. Equation (6) of the v0.3.0 SK manuscript is the choice u=e. The auxiliary law only supplies an exponential cost under a change of measure. It can be supported primarily at energies different from the target, including ones above the typical unweighted ground-state depth.

## Reweighting proof and limit order

[증명] For a fixed spin x perform the gauge conjugation carrying x to the uniform positive vector. Under the base law of the matrix write T_η={λ_max(A)≤2+η}; it is independent of the gauge choice and P(T_η)→1 for each fixed η>0. Tilt the matrix law by the nonnegative density proportional to the stability indicator of this spin times exp(2nλ(u)e(x)). The normalizing constant times 2^n has log per site F(λ(u))+o(1) with F(λ(u))=Σ(u)+2λ(u)u. This is the single-configuration calculation in the release source, lines 161 through 184 and 630 through 654.

[증명] In this tilted law the top eigenvalue tends in probability to θ+1/θ. This uses the row mean 2u, centered variance V, GOE regression and the Schur complement in the release source, lines 655 through 705. Multiplication of the Gaussian by a log-concave factor on the convex stability event preserves the concentration constant by the contraction theorem. The eigenvalue is √(2/n)-Lipschitz in the independent standard Gaussian entries. As derived at lines 701 through 740, for 0<η<δ(u),

    P_u(T_η) ≤ exp{−n[δ(u)−η−o(1)]²/4}.

[증명] On the energy window the factor undoing this tilt is at most exp(−2nλ(u)e+2n|λ(u)|ε). Thus summing over configurations and inserting T_η,

    limsup_n (1/n) log E[1_{T_η} Z_n(e,ε)]
      ≤ Σ(u) + 2λ(u)(u−e) + 2|λ(u)|ε − (δ(u)−η)²/4.

The substitution differs from lines 742 through 747 of the release only in keeping u fixed while undoing the tilt at e. Markov's inequality on T_η gives the claimed probability bound up to arbitrary positive slack. For the mean use E[1_T log(1+Z)]≤log(1+E[1_T Z]) and E[1_{Tᶜ}log(1+Z)]≤P(Tᶜ)log(1+2ⁿ). Take limsup in n for fixed ε,η, then ε↓0, then η↓0. This also explains the positive-part operation when the exponential expectation upper bound is negative.

## Why changing u improves the displayed bound

[증명] At u=e the derivative of Σ(u)+2λ(u)(u−e) vanishes, since Σ'(u)=−2λ(u). On the correlated zero-margin branch, 2u>1, 0<V<1, and dV/dt=s[(t+s)²−V]>0. The inequality 2u>1 follows already from 2u+V>2. Also dt/du=2/V>0. Differentiating θ²−2uθ+1−V=0 gives θ'=(2θ+V')/[2(θ−u)]>0, hence δ'(u)=(1−1/θ²)θ'>0. The derivative at u=e of the whole trial expression is therefore −δ(e)δ'(e)/2<0. Wherever the earlier right-hand side is positive, some fixed slightly larger auxiliary u strictly improves it. This calculation does not determine the exact quenched count or prove an inequality for a TAP 1RSB curve.

## Directed witness and failure control

| 근거 | Target e | Auxiliary u | Earlier upper value (rounded) | Auxiliary upper value (rounded) | Gain larger than |
|---|---:|---:|---:|---:|---:|
| [구간산술 인증] | 0.70 | 0.7012 | 0.1005929111 | 0.1005905293 | 0.00000238 |
| [구간산술 인증] | 0.72 | 0.7247 | 0.0807895350 | 0.0807566480 | 0.00003288 |
| [구간산술 인증] | 0.74 | 0.7512 | 0.0592356943 | 0.0590735898 | 0.00016210 |
| [구간산술 인증] | 0.75 | 0.7658 | 0.0477900334 | 0.0474923766 | 0.00029765 |
| [구간산술 인증] | 0.76 | 0.7814 | 0.0358945017 | 0.0353910367 | 0.00050346 |

[구간산술 인증] Each input energy is a decimal rational. Run `python3 -B tilt_bound.py` here. Directed bisection brackets t, using monotonicity d(t+s)/dt=V>0. Every displayed comparison uses the difference of an enclosed old value and an enclosed auxiliary value. At e=0.72 and u=0.7247 the stronger claim that the gain exceeds 0.0000330 returns FAIL. The gain exceeds 0.0000328 and is strictly below 0.0000330. This control refers to the two specified expressions. The intervals with directed decimal endpoints are in energy-tilts.csv, and comparison.log reports both signs.

## Sources

[증명] The matrix tilt and its concentration estimate follow [Jang, Propositions 3.1 and 3.3 and Corollary 3.2](https://github.com/8rulerstar/gaussian-sk-energy-boundary/blob/5287eb678613f5226db8f742e1a61c8999e90964/manuscript.tex#L221-L284) with the full-cube normalization supplied in [v0.3.0 SK manuscript, §5, equation (6)](../../../v0.3.0/stable-counts/sk-stable-counts.tex). The contraction input used there is [Fathi, Gozlan and Prod'homme, Theorem 1](https://arxiv.org/pdf/1904.06053). The energy restriction in this note concerns discrete hard stable states. The related marginal TAP calculation is [De Chirico and Leuzzi, Fig. 2 and Table I](https://arxiv.org/pdf/2609.04006#page=4).

[수치만] The pinned repository source uses the matched energy in the statement of its explicit deficit, though the concentration calculation is formulated for a general tilt. A text search of the manuscript and an arXiv/web search for a published optimized penalty of this exact form did not establish a priority claim. The task-level literature record documents the database coverage. The improvement above is relative specifically to equation (6) displayed in the release.
