# Positive margins and moment windows above depth .74574

[구간산술 인증] For zero-margin SK local energy counts, a positive typical lower exponent persists on the whole interval \([.74574,.7507]\). At the right endpoint it exceeds \(0.0001176267267778711\). At depth \(.75\) it exceeds \(0.003253962287460251\). The one-state targets use positive margins and a moment window through order four. The lower exponent is \(J_i(R_i)+R_i^2-e^2\) whenever \(e\in[L_i,R_i]\), with all ten choices listed in [the endpoint table](primary-bounds.csv). On overlaps one can take the largest value. The claim uses the finite-window bridge and concentration estimates proved in the underlying draft. [Transfer argument](../../lower/continuation.md) · [Moment windows](../../refinements/PROOF.md)

## Target and second moment

[증명] Fix the right endpoint \(R\) and its listed \(b_R>0\). In the translated family take \(v=2-2R-10^{-5}\), \(b=b_R+2(e-R)\), \(m=2e\), \(M=m^2+v\). Let \(\mu\) be the Gaussian tilt of \(N(e,1)\) by \(\mathbf1_{x\ge b}\exp(l_0x+g_0x^2)\), with mean \(m\) and variance \(v\). Both laws and all four constraints expressed using \((x-b)^j,\ 1\le j\le4\), are translates along the segment. Write \(p(z)={\mathbb E}_{X\sim N(z,1)}[\mathbf1_{X\ge b}\exp(l_0X+g_0X^2)]\). Then
\[
 J=\log 2-e^2/2+\log p(e)-l_0m-g_0M .
\]
Translations preserve differential entropy and variance, so \(J(e)=J(R)+R^2-e^2\). The one-state tilted product law retains probability tending to one in each fixed moment window about \(\mu\).

[증명] The central quadratic trial in [the cap verifier](../../lower/exact/cap_verify.py) has vanishing constant and odd Taylor terms, with second derivative \(K=v[m^2-(2-v)^2]/(2-v)<0\). At each endpoint the fourth derivative divided by \(4!\) is enclosed below zero up to \(|q|=.1\), proving strict central domination by Taylor's formula. At intermediate energies only a small neighborhood of zero is needed from this trial, since \(K<0\) and the trial is analytic. On compact subsets away from zero, each endpoint uses either the quadratic bound or the quartic moment bound \( -k((x-b-2.3)^2-1.82)^2\), \(k=.00144\), separately in both replicas. The bound on shift optimization, orthant bridge and change of measure are as in the cited moment-window argument. Each accepted compact panel uses a fixed dual feasible across the panel and an outward value plus derivative bound. [Quartic row calculation](../../refinements/PROOF.md)

## Near complete overlap

[증명] Put \(\alpha=(1-q)/2,\ u=2\alpha,\ w=1-\alpha,\ l=l_0/2,\ g=g_0/2\). In the agreement block Cauchy-Schwarz on the two correlated coordinates gives \(I_+(z)\le p(z)\) for the quadratic tilt. The function \(-z^2/2+w\log p(z)\) is strongly concave of modulus one by Gaussian convolution of a log-concave weight. Since \(p'(e)/p(e)=m-e=e\), its supremum is at most \(-e^2/2+w\log p(e)+e^2\alpha^2/2\).

[증명] In the disagreement block, the two coordinates have correlation \(u-1\). Their nonnegative margin event implies \(X+Y\ge2b\). After multiplying by \(\exp[L(X+Y-2b)]\) there and removing the indicator, direct Gaussian integration gives, for \(L\ge0\),
\[
\sup_z[-z^2/2+(u/2)\log I_-(z)]
\ \le\ \frac{u^2(l+L)^2}{1-4gu}-uLb-\frac u4\log[(1-2gu)(1-2g(2-u))].
\]
Indeed the shifted normal moment has log equal to
\([2gz^2+2z(l+L)+u(l+L)^2]/(1-2gu)-\frac12\log[(1-2gu)(1-2g(2-u))]\) before the constant \(-2Lb\). The displayed supremum follows by completing its square in \(z\). The choice \(L=b(1-4gu)/(2u)-l\) is nonnegative on each panel where this bound is used. It gives the bound \(-b^2(1-4gu)/4+ubl-(u/4)\log[(1-2gu)(1-2g(2-u))]\). Combining the two blocks, the combinatorial entropy and the two tilts undone over the gates gives the following bound on excess over \(2J\) at \(q<1\):
\[
 -J+H(\alpha)-\alpha\log p(e)+e^2\alpha^2/2
 - b^2(1-4gu)/4+ubl-(u/4)\log[(1-2gu)(1-2g(2-u))].
\]
At \(q=1\) the replicas coincide and their exponent is \(J\). To use compact-overlap pair estimates at finite \(n\), end them at any fixed \(q'<1\) close enough for \(H((1-q')/2)<J\) and use the elementary Hamming count thereafter. On intermediate overlaps up to \(q'\), the displayed bound applies on a compact set with \(u>0\). The two-window tilt-undo errors vanish as the widths shrink. The energy-dependent argument only needs fixed strict margins on such compact sets.

## Interpolation and concentration

[증명] At each fixed overlap with both block sizes \(k_\pm\ge3\) and both replicas constrained separately, the gate with tolerances in \((x-b)^j\) translates exactly. Apply the finite-size density identity for the common fields in each block to the translated event. After the quadratic adjustment to \(2J\), Hölder bounds the interior excess by the chord of its endpoint values with correction at most \(\theta(1-\theta)c^2\sum_\pm(k_\pm-1)^{-1}/4\), where \(c=2(R-L)\). This vanishes uniformly on overlap compacts. Each compact away from zero and the endpoints thus inherits strict domination for sufficiently thin fixed windows. Since \(J>0\), Hamming counting covers a terminal neighborhood for each interior energy. [Finite-size identity](../../translated/PROOF.md)

[증명] Near zero use the common matching quadratic tilt for both replicas and the strongly concave shift computation. With a binomial prefactor \(O(n^{-1/2})\), the overlap Gaussian sum \(\sum_q n^{-1/2}\exp(-c n q^2)\) stays bounded. Use the canonical weighted count restricted to thin moment windows, as in the compact-support transfer of the moment-window proof. The concentration argument is applied to the underlying count at zero margin in an arbitrary fixed energy window, with strictly positive margins for the subfamily. This yields with probability tending to one a count exceeding \(\exp(n\gamma)\) for each \(\gamma<J\). [Canonical second-moment and amplification details](../../lower/continuation.md) · [Compact-support transfer](../../refinements/PROOF.md)

## Reproduction

[수치만] The shift and multiplier proposals in [trials.csv](trials.csv) are selected with floating point Gaussian integrals. The scalar crest search compares the quartic and quadratic trials at and around \(q=.75\); the margin is rounded upward in units of \(10^{-5}\). The optimization is restricted to the tested family and overlap band. Its output supplies no variational optimality guarantee. [Scalar trials](search.csv)

[구간산술 인증] Run the following commands from this directory with Python, SciPy, NumPy and python-flint. The primary pass uses Owen's integral for the Gaussian probability and a boundary recurrence for moments through eight. The replay uses the correlation integral and derivatives of a Gaussian generating function. Both use Arb, the same float trial proposals and the same analytic inequalities. They use different panel evaluation points, independent one-body pressures, and different interval expressions for the quartic correction. On every endpoint the unchanged quartic evaluator at \(q=.775\) certifies a negative value and returns a positive value after the agreement shift is moved by .35. Positive mutant scores assert failure of that trial. The table labels \(J_\mathrm{lo},J_\mathrm{hi}\) round outwards.

~~~sh
python -B search.py > search.log
python -B table.py > proposals.log
python -B check.py --workers 4 > primary.log
python -B check.py --workers 4 --independent > replay.log
python -B compare.py
~~~

[수치만] Direct integration of the quartic pair tilt gives candidates for a further gain. At \(e=.75,b=.04\), modify the target law by the factor \(\exp[-.015\psi(x-b)]\) and recalibrate its linear and quadratic coefficients. The computed \(J=.00855289818\); the largest optimized trial on nine prescribed overlaps \(.72,.75,.78,.80,.83,.86,.89,.92,.95\) is about \(-.000953\). At \(e=.7507,b=.08\), retaining the quadratic one-body target gives \(J=.00309462529\), with largest trial on the same grid about \(-.000216\). At \(e=.751,b=.10\) that target gives \(J=.00010136562\) and grid maximum about \(-.000686\). Compact Gauss-Legendre quadrature and separate half-line Gauss-Laguerre quadrature differ by at most \(2.56\times10^{-9}\) in their 27 overlapping dual evaluations. These trials require whole-overlap verification and, for the perturbed one-body law, a central argument with its own tilt. The certified bounds above use the 20-endpoint calculation. [Finite-grid optimizer](quick.py) · [Finite-grid output](quadrature-40.csv) · [Half-line calculation](direct_quartic.py) · [Cross-check](quartic-direct.csv)
