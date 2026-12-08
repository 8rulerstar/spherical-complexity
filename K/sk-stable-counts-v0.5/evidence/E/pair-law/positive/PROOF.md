# A positive typical SK count at depth 0.75

[증명] [구간산술 인증] Write $Z_n(\eta)$ for the full-cube count at $|e_x-.75|<\eta$, with all local fields nonnegative and field variance at most $2-2e_x$. Then for every $\alpha<0.002849096845140589328682327$ and all sufficiently small $\eta>0$,
$$\lim_{n\to\infty}\mathbb P\big\{Z_n(\eta)\ge \exp(n\alpha)\big\}=1.$$
A subfamily at positive margin $b=.093$, mean field $m=1.5$ and variance $v=.4999$ supplies the lower bound. The alternative choice $b=.10$, $v=.499$ gives $0.001680072489177433191657313$. At $b=0$, $v=.5$, the entropy-maximizing prescribed one-site law instead has positive pair excess at $q=.83$. [Exact-marginal trial](../PROOF.md) · [Positive-margin certificate](certificate.log)

## Three parameter choices

[구간산술 인증] Each threshold in the single-rate column is rounded down. The central interval bounds the second derivative of a smooth majorant. The middle interval bounds the pair excess itself. The last interval counts all spin partners in Hamming balls around $x$ and $-x$. These three closed intervals cover all absolute overlaps.

| $b$ | $v$ | Single-rate lower bound | Central cutoff | Central leaves | Middle cutoff | Middle leaves | Hamming entropy slack at cutoff |
|---:|---:|---:|---:|---:|---:|---:|---:|
| .093 | .4999 | .002849096845140589328682327 | .002 | 1024 | .9994 | 2275 | $>.00011562$ |
| .10 | .499 | .001680072489177433191657313 | .01 | 512 | .9997 | 901 | $>.00020935$ |
| .10 | .4975 | .001190753531599031 | .01 | 256 | .9998 | 791 | $>.00016972$ |

[증명] Let $g=(1-A)/2<0$ and choose $\lambda$ so that the tilted density $p(x)\propto\mathbf1_{x\ge b}\exp(\lambda x+g x^2)\phi(x-e)$ has mean $m=2e$ and variance $v$. With $t$ the standardized distance from its cutoff, $B=(t+\phi(t)/\Phi(t))/(m-b)$, $A=B^2$ and $e+\lambda=Ab+tB$. The identities used for the rate are
$$1-\tfrac{\phi(t)}{\Phi(t)}\big(t+\tfrac{\phi(t)}{\Phi(t)}\big)=vB^2,\qquad
 s=\log2-e^2-\tfrac12\log A+(e+\lambda)^2/(2A)+\log\Phi(t)-\lambda m-g(m^2+v).$$
A root gives the unique maximizing law by the relative entropy inequality, and its common shift has its optimum at $e$. The certified roots, signs of the multipliers and strict one-state bounds appear in the scalar log. [Scalar certificate](one-tail.log)

## Pair bound

[증명] In each agreement or disagreement block let $r=q$ or $-q$, $w=(1+r)/2$, and $G_{z,r}$ be the Gaussian reference with means $z$, unit variances and correlation $r$. For arbitrary $l$ and $g_q\le0$ let $J(z,r)$ be the logarithm of the row integral of $\mathbf1_{X,Y\ge b}\exp(l(X+Y)+g_q(X^2+Y^2))$ under $G_{z,r}$. Gaussian log concavity gives second shift derivative at most $-1$ for $-z^2/2+wJ(z,r)$. Its derivative is $E_{\rm tilt}X-2z$. Thus for any trial $z$, adding half the squared derivative bounds the shift supremum from above. Define $U(q)$ by summing these upper bounds, adding $\log2+H_2((1+q)/2)-2lm-2g_q(m^2+v)$, then subtracting $2s$. The finite-size prefactor for the tilted pair is $O(n^{-1/2})$ per overlap on compact subintervals of $(-1,1)$, by the Gaussian shift integral and the two common-sum bridge density bounds. The independent one-state pressure has a prefactor bounded below by a positive constant. [Pressure and bridge details](../../lower/continuation.md)

[증명] The verifier shifts $X,Y$ by $-b$ before Gaussian completion of squares. Its zero-threshold integral uses shift $z-b$ and linear coefficient $l+2bg_q$, followed by adding $2lb+2g_qb^2$ to the logarithm. The shift cost still uses $z$, and the row mean used in the derivative has $b$ added back. The bivariate CDF in the completed-square formula is increasing in each common threshold and in the correlation. For derivative bounds the shared engine differentiates the CDF via its explicit threshold and correlation partials and uses Arb power series on intervals. [Positive-margin calculation](verify.py) · [Shared Arb implementation](../../lower/exact/verify.py)

[구간산술 인증] At the center keep $l=\lambda$, $g_q=g$ and use trial shifts $e\pm evq/(2-v)$. At $q=0$ the shift residual and its derivative along the stationary tangent vanish. The majorant is even, equals zero at zero, and its second derivative there is
$$v(2-v+2e)(2e+v-2)/(2-v)<0.$$
On all central leaves the complete second derivative stays below $-0.0000220118$ for $(.093,.4999)$, below $-0.0001729531$ for $(.10,.499)$, and below $-0.00092230$ for $(.10,.4975)$. This gives a strictly negative quadratic upper bound in $q$ on each full central interval. [Directed arithmetic](certificate.log)

[구간산술 인증] For each middle leaf the code selects fixed trial coefficients by interpolating proposals at the leaf midpoint. It evaluates the majorant at the midpoint and adds a rigorous derivative interval times the deviation from the midpoint, keeping all four coefficients fixed on that leaf. Subdivision continues until the upper endpoint is negative. The largest accepted upper bounds in the same order are less than $-2.57\cdot10^{-13}$, $-1.64\cdot10^{-10}$ and $-2.60\cdot10^{-9}$. Integer-rational checks on leaf endpoints enforce complete coverage. At $q=.779$ increasing only the agreement shift by $.10$ makes the corresponding upper bounds positive, while the unperturbed inputs have strictly negative upper bounds. Hence the altered trials fail the same test. [Leaf data for $v=.4999$](boxes-.0001.csv) · [Leaf data for $v=.499$](boxes-.001.csv) · [Leaf data for $v=.4975$](boxes-.0025.csv)

[증명] At the last cutoff put $\delta=(1-|q|)/2$. The number of Hamming partners in this entire range is at most $2\exp[nH_2(\delta_{\max})+o(n)]$ per spin. The finite-width gated weight of each partner is at most $\exp(n[\lambda m+g(m^2+v)+O(\varepsilon)])$. Relative to the square of the weighted expectation the exponent is at most $H_2(\delta_{\max})-s+O(\varepsilon)<0$ for sufficiently small fixed gates. At the three earlier cutoffs $.9993,.9996,.9997$, respectively, the identical entropy-only comparison fails. Changing the sign of one entire spin configuration preserves its fields and the count, so positive and negative overlaps obey the same estimates. [Endpoint sign comparisons](one-tail.log)

## From the weighted estimate to the typical count

[증명] Restrict the weighted one-state count to a small fixed neighborhood of its prescribed mean and variance. Differentiability of its pressure gives exponentially small weighted loss. On the central leaves the pair uses the same tilt as the one-state weight, so the gated restriction cannot increase the bound. The Gaussian sum of the central $O(n^{-1/2})e^{-cnq^2}$ terms is bounded. On middle leaves, gate replacement by a different tilt costs at most $C\varepsilon$ in the normalized exponent; the finite set of accepted leaves has a strictly negative maximum. The Hamming estimate treats the rest. Thus the gated weighted count has bounded relative second moment, and Paley–Zygmund followed by removing the weight gives $\exp[n(s-O(\varepsilon))]$ configurations with probability bounded below by a positive constant.

[증명] For each target width $\eta$, choose the internal energy and norm gates strictly inside the target near $(.75,\sqrt v)$, using the positive slack $0.5-v$. The interval for the squared norm relative to $m=1.5$ bounds the empirical variance from above. The positive margin $b$ gives strict slack at the desired zero margin. For $M=\lceil e^{n\alpha}\rceil$, apply the order-statistic concentration bound to the $M$-th largest minimum of the coordinate, energy and norm slacks. Its variance is at most $4/\log(n/2)+4/n$, so the fixed positive slack on the positive-probability event upgrades the stated relaxed gates to probability tending to one. Sending the internal gate width down also permits every $\alpha<s$. [Amplification proof and hypotheses](../../lower/continuation.md)

## Independent check and replay

[수치만] The saddle search evaluates correlated Gaussian probabilities through Owen's function and solves four stationarity equations. A separate implementation integrates in internal and cross-field coordinates, solves the moment constraints independently and matches the computed finite-overlap local peak at the requested point $(b,v)=(.10,.499)$: $q\simeq.77807969$, excess $-.000283772393231$. For $(.093,.4999)$ the two results give $q\simeq.77955981$, excess $-.0000390773329166$. These local searches help choose trials; the covering proof verifies the fixed trial bounds even if a floating-point optimizer misses a saddle. [Independent overlap integrator](../../pair/rescue_refine.py) · [Cross-check at each competing peak](../../pair/rescue-selected.csv) · [Computed proposals](dual.csv)

[구간산술 인증] The certifying commands below are relative to this folder, require Python 3 and use the adjacent E subdirectories as imported sources. The interval sweep requires `python-flint==0.8.0`. SciPy and NumPy are needed to regenerate the supplied dual proposals, which are optional inputs to the independently replayable inequalities. A common certificate file is intentionally referenced through a relative path. [Literature record](../../sources/E.md)

```sh
python3 -B one_and_tail.py
python3 -B verify.py
```

[증명] The folder contains `PROOF.md` (statement, proof and replay), `trials.py` (proposal search), `dual.csv` (three sets of proposals), `samples.log` (numerical scan summaries), `one_and_tail.py` and `one-tail.log` (scalar and endpoint checks), `verify.py` and `certificate.log` (continuous directed checks and rejection controls), and the three `boxes-*.csv` files linked above (leaf partitions).
