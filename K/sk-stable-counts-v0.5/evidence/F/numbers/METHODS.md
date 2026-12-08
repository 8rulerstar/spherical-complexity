# Scalar upper and a certified finite-depth lower

[증명] We use the depth convention \(m=2e,\ k=2-m\), taking the system-size limit before shrinking the energy window. The quantity \(U\) is the spectral variational upper in [the spectral calculation](../../E/active-goal/spectral/PROOF.md). The number \(L=J_{\rm cap}\) is the proved typical exponent for the smaller family of stable states with local-field variance at most \(k\). All five depths fall between \(e_c=0.67213297588087786\ldots\) and the certified cap contact \(e_B>0.74564467728126\). Thus \(L\) is a lower bound for the unrestricted typical stable count, including at .675 which was absent from the older comparison table. [Cap theorem and its interval of validity](../../E/map/METHODS.md)

[구간산술 인증] Entries below are rounded to nearest at 18 digits after the decimal point. Each column is enclosed separately in a decimal interval of width \(10^{-28}\). The difference column compares the two displayed constructions. It is an upper bound on the discrepancy \(U-\underline s\), where \(\underline s\) denotes the true lower typical exponent. [Directed intervals, saddle variance, precision and tilts](bounds.csv) · [Independent quadrature](independent.log)

| \(e\) | \(U\) | \(L=J_{\rm cap}\) | \(U-L\) |
|---:|---:|---:|---:|
| .675 | 0.122972582613963208 | 0.122924065653088118 | 0.000048516960875090 |
| .68 | 0.118696207487013299 | 0.118335441322779089 | 0.000360766164234210 |
| .69 | 0.109780386533950640 | 0.107965885371795029 | 0.001814501162155611 |
| .70 | 0.100315953448659728 | 0.096013210994991649 | 0.004302742453668079 |
| .72 | 0.079429981536354709 | 0.067378878633861985 | 0.012051102902492724 |

[증명] The [previous comparison](../../E/active-goal/comparison/METHODS.md) compares the variance gate against the positive-margin inclusion lower at these energies. The positive-margin inclusion uses a law of the same variance \(k\) with additional support restriction, or yields only a trivial probability bound, so it cannot have a greater one-spin entropy. The archived translated families all start above .72. Among the lower bounds in that comparison with an actual finite-depth numerical certificate, the variance gate wins here. The tapered [sharp coefficient theorem](../../E/active-goal/sharp-edge/PROOF.md) identifies an asymptotic as \(e\downarrow e_c\) with no error constant and positive validity radius supplied together. Substituting a fixed number into its cubic leading term cannot give a certified extra lower. Adding a Rayleigh condition with fixed target and relaxing the variance by .000025 gives a larger certified lower at all five depths. Its full overlap covering and 18-digit values are in the companion note. [Fixed-depth perturbation](PERTURBATION.md)

## Scalar equations and optimality

[증명] Put \(r(t)=\varphi(t)/\Phi(t)\), \(z(t)=t+r(t)\), \(w(t)=1-r(t)z(t)\). A Gaussian kernel \(\exp(ph-ah^2/2)\) supported on \(h\ge0\), with \(p=t\sqrt a\), has mean \(z(t)/\sqrt a\) and variance \(w(t)/a\). Enforce mean \(m\) by putting \(a=(z(t)/m)^2\). Its one-state exponent at \(v=w(t)/a\) is
\[
 S(t)=\log(2\Phi(t))-\tfrac12\log a +[1-tr(t)-v]/2-e^2.
\]
This follows from \(\log2-\frac12\log(2\pi)+H(\mu)-v/2-e^2\), or equivalently the tilted Gaussian normalizer. At fixed \(m\), the unnormalized row density's quadratic multiplier is \((1-a)/2\). The variance is strictly increasing in this multiplier because its derivative is the positive Schur complement of the covariance of \((h,h^2)\). The one-spin canonical law therefore attains the given variance exactly and is the entropy maximizer at that variance. The hard-cap root \(t_1\) solves \(w(t)/a=k\); then \(J_{\rm cap}=S(t_1)\). The unrestricted annealed root \(t_0\) solves \(z(t_0)=m\).

[증명] Between these roots set \(u=v/k-1\), \(f(u)=(\log(1+u)-u+u^2/2)/2\). The scalar saddle solves
\[
 a-1 = \frac{u^2}{k(1+u)}.
\]
On this interval \(v\) decreases as \(t\) increases and \(a\) increases; \(0<u<1\) at the signed root. At the crossing the supporting line of convex \(f\) and the row exponential tilt give the global upper over \(v\le2k\); for \(v\le k\) use the function \(f((v/k-1)_+)\) in that same supporting-line argument. The matching Gaussian gives the same rate from below for the scalar optimization. On \(v\ge2k\), the possible upper \(\Sigma-f(1)\) is smaller at all five energies by a strict directed check. Consequently \(U=S(t_*)-f(u)\) is actually the scalar optimum. This argument identifies the scalar variational value and imposes no attainability assumption on the stable configurations of the SK disorder.

[구간산술 인증] The primary calculation uses 256-bit Arb balls, sign bisection in \(t\), and independent box rounding for each result. The tested bad upper \(U(.70)<.1003159\) and the bad difference \(U(.70)-L(.70)<.004302\) are each rejected by the same evaluator that accepts their relaxed versions. It also compares all archived overlapping tabulated points to their old enclosures at the agreed tolerance. [Program](certify.py) · [Output](certify.log)

[수치만] A separate 62-decimal implementation solves for \(p,a,y\) in physical rather than standardized field units. It uses the stationary semicircle resolvent, calculates the entropy by integrating the normalized row law, and calculates the angular cost by an independent log integral with eigenvalues \(2\cos\theta\). All 15 results are strictly inside the directed intervals. [Program](independent.py)

From this directory, using Python with python-flint and mpmath, run

~~~sh
python -B certify.py
python -B independent.py
python -B rayleigh.py
python -B rayleigh_replay.py
~~~
