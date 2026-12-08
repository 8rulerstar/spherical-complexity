# A finite-depth residual Rayleigh constraint

[증명 · 구간산술 인증] For the five depths in the table, put \(m=2e,\ k=2-m,\ v=k+.000025,\ a=-.0001\). The local lower typical exponent of the unrestricted hollow GOE stable count is at least \(L=S(e,v)-a^2/4\), where \(S(e,v)\) is the one-state rate at prescribed mean and variance in [the scalar calculation](METHODS.md). Each assertion concerns one indicated depth in the system-size limit followed by the shrinking-energy-window limit.

| Depth | Lower \(L\) | Gain on variance cap | Spectral \(U-L\) |
|---:|---:|---:|---:|
| .675 | .122924358076960325 | .000000292423872206 | .000048224537002884 |
| .680 | .118336255871332778 | .000000814548553689 | .000359951615680520 |
| .690 | .107967771678450928 | .000001886306655899 | .001812614855499712 |
| .700 | .096016207430826139 | .000002996435834490 | .004299746017833589 |
| .720 | .067384221117359148 | .000005342483497163 | .012045760418995561 |

[구간산술 인증] Decimal enclosures have width \(10^{-28}\). The full overlap proof uses one outgoing 260-bit Arb computation. [Directed intervals](improved.csv) · [Program](rayleigh.py) · [Output](rayleigh.log)

[수치만] An independent calculation in physical field coordinates integrates the one-spin entropy and checks the rates and gains. It also computes the product curvature by optimizing the independent entropy Hessian in two signed-moment coordinates. Removing the residual Rayleigh condition switches its sign at every depth. This cross-check is independent of the Taylor certificates and the concentration estimate below. [Program](rayleigh_replay.py) · [Output](rayleigh_replay.log)

## Moments of the gated count

[증명] Let \(u=\sigma/\sqrt n\). In the full GOE the diagonal entries have variance \(2/n\) and off-diagonal entries variance \(1/n\). Set \(m_u=u^TAu,\ v_u=\|Au-m_u u\|^2,\ w_u=(Au-m_u u)/\sqrt{v_u}\). Count spins with fields at least \(b\), with \(m_u,v_u,w_u^TAw_u\) in shrinking gates at \(m,v,a\). Initially set \(b=0\). Given \(Au\), the quadratic residual is an independent \(N(0,2/n)\). Its gate costs \(a^2/4\) in the exponential rate. Gaussian row tilting at the prescribed two moments gives \(S(e,v)\). For the annealed lower, use open moment windows and the law of large numbers of the tilted single-spin Gaussian law, with its scalar common shift restricted to a neighborhood of its saddle. The reverse bound follows by the identical exponential tilt. [One-field rate](METHODS.md) · [One-column conditional GOE calculation](../../E/active-goal/deep-center/GAUSSIAN.md)

[증명] Fix two unit spin columns with overlap \(q\), aligned fields \(X_i,Y_i\), and signs \(s_i=\sigma_{1i}\sigma_{2i}\). On the limiting single-spin gates set
\[
 x=n^{-1}\textstyle\sum_i s_i(X_i-m)/\sqrt v,\qquad
 y=n^{-1}\textstyle\sum_i s_i(X_i-m)(Y_i-m)/v .
\]
Both spin-to-other-residual inner products equal \(x\) by symmetry of \(A\), and the residual-residual inner product equals \(y\). Thus \(|x|,|y|\le1\). Put \(Q=1-q^2,\ K=x^2/Q,\ B=y+qK\). Orthogonal projection gives \(K\le1\). Given the initial columns, the mean of each Rayleigh statistic and the variance of their average are
\[
 d=mK+2\sqrt v\,x(B-q)/Q,\qquad n^{-1}[(1-K)^2+B^2].
\]
Applying the exponential Markov bound for two gates with common multiplier \(na/2\) to the sum of the Rayleigh statistics gives an extra exponent relative to twice the one-spin Rayleigh probability of at most
\[
 G=a d+\tfrac12a^2[(1-K)^2+B^2-1].
\]
This affine bound remains valid at singular covariance. Alternatively discard both Rayleigh conditions to bound the extra exponent by \(a^2/2\). In shrinking neighborhoods use the actual projections of both residuals; the differences from the formulas above tend uniformly to zero on overlaps bounded away from \(\pm1\), since all covered second moments stay bounded and \(v>0\). Spin reversal allows \(q\ge0\). [Conditional mean and covariance](../../E/active-goal/deep-lower/PROOF.md)

## The field-only pressure and its population center

[증명] Write \(\ell_0,g_0\) for the single-field linear/quadratic tilt relative to a standard Gaussian translated by \(e\). On \(0\le q\le.1\) use
\[
 \ell=\ell_0+[.54-.8(e-.70)]q^2,\qquad g=g_0+(e-1)q^2<0.
\]
Tilt the true two-spin Gaussian field law by the two orthant indicators and \(\exp\{\ell\sum(X_i+Y_i)+g\sum(X_i^2+Y_i^2)\}\); the result normalized to mass one is the canonical pair law. On the shrinking moment gates the inverse tilt is constant to exponential accuracy as the widths tend to zero. Its raw count has a sign-block scalar shift objective. Each block has normalized shift objective of second derivative at most \(-1\), so its supremum is at most its value at a trial shift plus half the squared derivative there. The two trial shifts are \(e\pm [ev/(2-v)]q+(e-1)q^2\). The resulting explicit even field-only excess upper \(P(q)\), centered by \(2S(e,v)\), has \(P(0)=0\); differentiating at zero gives
\[
 [q^2]P=T_2=v(2-v+m)(m+v-2)/[2(2-v)].
\]
The Gaussian block comparison bounds the exact canonical normalization up to \(\exp[o(n)]\) uniformly for compact overlaps. This includes its shared cross-block Gaussian sum. [Block comparison and saddle](../../E/active-goal/krylov-concentration/PROOF.md) · [Pressure evaluator](../../E/lower/exact/verify.py)

[구간산술 인증] Compute the terms through degree eight at zero, and enclose the tenth Taylor derivative divided by \(10!\) over 12 contiguous cells of \([0,.1]\). Odd derivatives at zero vanish by sign-block symmetry. Taylor's theorem gives \(P(q)\le T_2 q^2+C_4q^4\) throughout. Strict negative upper bounds for \(C_4\) in order of increasing depth are \(-.26,-.25,-.21,-.17,-.105\). Constants displayed here are rounded outward.

[증명] For \(\rho\in[-.025,.025]\) consider a single sign block with covariance \(\left(\begin{smallmatrix}1&\rho\\\rho&1\end{smallmatrix}\right)\), common shift \(z\), its orthant truncation and the above two Gaussian tilts evaluated at \(q^2=\rho^2\). Write \(h(\rho,z)=E X\), \(D(\rho,z)=E[(X-m)(Y-m)]\). The actual maximizing shift solves \(h(\rho,z)=2z\). The derivative \(\partial_z h=\operatorname{Var}(X+Y)/(2(1+\rho))\le1\), by the directional variance bound from the positive Gaussian precision, preserved under convex truncation and nonpositive quadratic tilting. Equivalently, add a linear shift in the direction \((1,1)\) and use log-concavity of its Gaussian convolution. Consequently the error of any trial shift is at most \(|h(\rho,z_{\rm trial})-2z_{\rm trial}|\), and its population derivative is \(z'=\partial_\rho h/(2-\partial_z h)\).

[증명] Let \(x_*,y_*\) be the canonical law's limiting empirical \(x,y\). The two block moments are weighted by \((1\pm q)/2\). The mean-value theorem therefore bounds \(x_*/q,y_*/q\) by the respective ranges over \([-q,q]\) of
\[
 [2z+2(1+\rho)z'-m]/\sqrt v,\qquad
 [D+(1+\rho)(\partial_\rho D+z'\partial_zD)]/v .
\]
The formulas apply also to sequences tending to zero, by continuous extension. The canonical law's convergence to those moments follows from the exact two-block shift comparison. [Canonical law of large numbers](../../E/active-goal/krylov-concentration/PROOF.md)

[구간산술 인증] The code evaluates the two ranges with 180 closed cells on \([-.025,.025]\). It differentiates an explicit bivariate Gaussian orthant probability to evaluate the truncated means and mixed moment, with directed integration for the probability itself. It verifies \(|2z-m|<.1\), \(|x_*/q|,|y_*/q|<2\). Denote \(d_*=d(x_*,y_*)\). The same ranges give a numerical lower \(\mu\le d_*/q^2\) and an upper \(C_1\ge(|\partial_xd|+|\partial_yd|)_{(x_*,y_*)}/q\). The more precise values, rather than their rounded display, enter the test below. [Values](rayleigh.log)

## Deviations from the canonical center

[증명] In the centered Gaussian pair row law the covariance operator has norm at most \(2(1+|q|)\) in the Euclidean norm of the \(2n\) physical fields. Indeed a linear test with vectors \(t_j\), after absorbing the spin signs, has variance at most \(2\|\sum_j\sigma_j t_j^T\|_F^2/n\le2(1+|q|)\sum_j\|t_j\|^2\). Restrict to the Gaussian support. The negative log density of the canonical law on this support is strongly convex with modulus \(c_G=[2(1+|q|)]^{-1}\). Orthant restriction and quadratic tilting preserve this modulus. For a Lipschitz observable of constant \(L_f\) this gives the one-sided bound \(\exp[-c_G t^2/(2L_f^2)]\) about its expectation. For completeness, approximate the convex support indicator by smooth convex potentials. With generator \(\mathcal L=\Delta-\nabla V\cdot\nabla\), the derivative-flow equation for the diffusion gives \(|\nabla P_t h|\le e^{-c_Gt}P_t|\nabla h|\). Integrating the entropy derivative of \(P_th\), Cauchy-Schwarz gives \(\operatorname{Ent}(h)\le E(|\nabla h|^2/h)/(2c_G)\). Use \(h=\exp(\lambda f)\), integrate the resulting differential inequality in \(\lambda\), then optimize the Chernoff parameter. Smooth and truncate the observable and pass to the limits. Convex smooth approximations to finite intersections of half-spaces converge on their relative interior, and Gaussian domination gives convergence of the normalizers and the bounded-observable integrals. This also proves the directional variance bound by the same argument after whitening the original row covariance.

[증명] For \(x\) use its linear definition with fixed \(m,v\). For \(y\), project each centered field vector onto the Euclidean ball of radius \(1.1\sqrt n\) before taking its signed inner product and dividing by \(nv\). The gated vectors already lie in this ball. The canonical population's centered second moment in each sign block is at most \(1+.025+.1^2<1.1^2\) by the one-row Gaussian covariance bound and the shift check. Hence clipping preserves the population limit. The two observables have Lipschitz constants \(1/\sqrt{vn}\) and \(\sqrt2(1.1)/(v\sqrt n)\). Their means converge to \(x_*,y_*\) along any converging overlap sequence by the population convergence and uniform integrability (the clipped product is bounded, and the linear test is uniformly square integrable by Gaussian concentration and convergence in probability). Thus for \(T=\max(|x-x_*|,|y-y_*|)\), using the clipped observables on the full canonical measure, all fixed-threshold tails have exponential rate at most \(-\chi t^2\), with \(\chi=.030<v^2/[8(1+.025)1.1^2]\). The union over two signs and coordinates affects only prefactors.

[증명] Expand \(d=m x^2/Q+2\sqrt v\,x(y-q)/Q+2\sqrt v\,qx^3/Q^2\) about the canonical center. Over \(|q|\le.025\), the coefficient bounding the second-order remainder by a multiple of \(T^2\) is at most \(m/Q+2\sqrt v/Q+6\sqrt v |q|/Q^2<4\), since both interpolated \(x\) values have magnitude at most one. Also \(B^2/2\le(3|q|+T)^2/2\le 9q^2+T^2\). Using \(0\le K\le1\) gives
\[
 G\le(a\mu+10a^2)q^2+|a|C_1 |q|T+(4|a|+3a^2)T^2 .
\]
The gate bounds \(T\) on a fixed compact up to vanishing window errors. Partition its range with fixed mesh, apply the canonical tail bound, then send the mesh width to zero. Since \(4|a|+3a^2<\chi/2\), taking the supremum of the resulting quadratic in \(T\) gives the global contribution at most \([a\mu+a^2(10+C_1^2/(2\chi))]q^2\). This argument uses only exponential rates, also for sequences of overlaps tending to zero.

[구간산술 인증] On \(|q|\le.025\), each resulting quadratic coefficient including \(T_2\) is below \(-3.30\cdot10^{-6}\), and the quartic remainder is negative. Setting \(a=0\) in exactly the same test instead returns a strictly positive coefficient at each depth. On \(.025\le|q|\le.1\) omit both Rayleigh tests and certify \(T_2/.025^2+C_4+a^2/(2\cdot.025^4)<-.0709\). On \(.1\le|q|\le.998\), use the archived overlapping rational cells with their fixed scalar row shifts and two dual multipliers, evaluated at the present energy and changed target moments. Bound each value by its midpoint evaluation plus an interval on its derivative times the centered interval. The program checks strict negativity on every cell, full coverage, and respective counts 163, 161, 171, 192, 233. For \(|q|>.998\) count the first gated state and at most \(2\sum_{j\le.001 n}\binom nj\) partners. The entropy cost is strictly below \(L\) throughout.

## Positive probability, stability and energy windows

[증명] At fixed depth adjust the scalar Gaussian tilt continuously to require \(X\ge b\) with the same moments \(m,v\). This is possible locally in \(b\) by the positive definite covariance of \((X,X^2)\) under the one-row law; its density is positive on an interval. The canonical two-row Gaussian integrals and their finite derivatives depend analytically on \(b\) near zero, by translating the integration domain before differentiating the Gaussian integrands. The one-state rate tends to \(L\). At zero overlap the product still matches exactly as the one-row tilt changes. The canonical upper is even in \(q\) for both signs of the overlap, and all normalized coefficients and remainders in the small-overlap tests extend continuously to \(q=0\). In particular the Taylor expansion still uses the two matching product saddles \(z(0)=m/2\). The small-overlap margin, moderate-overlap margin, finite middle covering and terminal Hamming margin are strict at \(b=0\). They persist for all sufficiently small positive \(b\) by compactness. The numerical choice of a positive margin is immaterial because the target counts have margin zero.

[증명] For each such fixed \(b\), taking moment widths slowly to zero yields a raw second-moment ratio \(\exp[o(n)]\); compactness of feasible \(q,x,y\) and the two-block estimates justify the shrinking-window upper, while the tilted one-row law gives the matching lower. Paley-Zygmund gives \(\exp[n(L_b-o(1))]\) seeds with probability \(\exp[-o(n)]\). The positive-margin Gaussian amplification and Hamming-ball repair preserve their exponential count in the hollow ensemble, for any fixed open energy interval about \(e\). Send \(b\downarrow0\) after this statement to obtain the displayed lower. The repaired configurations are counted by the original stability and energy event. [Amplification lemma with proof](../../E/active-goal/deep-center/AMPLIFICATION.md)

Reproduce in this directory with python-flint and mpmath installed.

~~~sh
python -B certify.py
python -B rayleigh.py
python -B independent.py
python -B rayleigh_replay.py
~~~
