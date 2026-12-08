# A coordinate test on the upper spectral subspace

[증명] Consider the local positive depth \(e\), write \(m=2e\), \(d=2-m\), and let \(U(e)\) be the one-state angular upper functional in the [spectral calculation](../spectral/). This section establishes a strict inequality below that functional under the hypotheses below. The reduction in the **log count** is qualitative. The numerical differences in the table are bounded test statistics of a unit vector.

**Statement.** Assume the maximizer \(v_*\) of the spectral upper is unique with a strict gap away from each of its neighborhoods, \(U(e)>0,\ d<v_*<2d,\ |m-v_*/d|<1\), and its entropy-maximizing nonnegative row law is a truncated Gaussian of positive precision. Define
\[
 s=v_*/d-1,\quad p=s/(s+d),\quad c^2=1-p(1+d^2/v_*),\quad
 B(h)=\sqrt p\, [1+d(h-m)/v_*].
\]
If for a finite \(k>0\)
\[
 \delta_k=\left|e^{-k^2c^2/2}\int\cos(kB(h))\,\mu_*(dh)-e^{-k^2/2}\right|>0,
\]
then the local upper quenched exponent (log-count in probability, or expectation of \(\log(1+Z)/n\)) is at most \(U(e)-\eta_e\) for some \(\eta_e>0\). The value of \(\eta_e\) may be decreased to keep this upper positive.

[구간산술 인증] The test with \(k=2\) gives signed differences \( -.00353840076\) at .70, \( -.01164612660\) at .72 and \( -.03365015922\) at .75. For those depths and each of the eight tabulated ones, strict positivity, the interior stationary variance, and a gap to the large variance branch follow from the spectral tangent bound. On \(v\le 2d\) strict convexity of the mean-constrained entropy cost around its optimizer gives uniqueness; on \(v\ge2d\) the uniform penalty \(f(1)\) gives a gap. [Directed checks](coordinates.csv) · [Large variance check](../spectral/verify.py) · [Independent half-line and angular quadratures](direct.log)

## Spectral weights of a fixed spin

[증명] Augment the hollow SK matrix by the independent GOE diagonal of variance \(2/n\). Its maximum absolute entry is \(o_{\mathbb P}(1)\) and its addition perturbs every aligned row and every energy window by at most this error. It suffices for an upper bound to work in the GOE with margin \(-\tau\) and enlarged energy windows and then send \(\tau\) to zero. The following calculations use unit semicircle measure \(\sigma\) on \([-2,2]\). Restrict to spectra of semicircle limit and extreme eigenvalues converging to the edges. This is a common typical event independent of the tagged spin. Shrinking deterministic typicality tolerances can be chosen sufficiently slowly. Conditional on the ordered eigenvalues the eigenbasis is Haar by orthogonal invariance.

For a fixed unit spin \(u=x/\sqrt n\) let \(\nu_n=\sum_i|\langle u,\phi_i\rangle|^2\delta_{\lambda_i}\). Conditional on any such deterministic convergent sequence of spectra, the large-deviation cost of \(\nu_n\) is
\[
 I(\nu)=\tfrac12 D(\sigma\Vert\nu).
\]
Here is a derivation in this setting. In a partition into intervals with positive limiting spectral frequencies \(s_j\), the masses have the Dirichlet distribution with parameters \(N_j/2\), by the normalized independent Gaussian representation of a spherical vector. Stirling's formula for its density gives the simplex rate \(\frac12\sum s_j\log(s_j/p_j)\); diverging costs at a face with \(s_j>0,p_j=0\) follow also by integrating its beta marginal. Partitions may use arbitrary interior cuts avoiding atoms of the candidate limit and include all endpoint eigenvalues in their extreme cells. Finite-partition neighborhoods, refinement and compactness on a bounded support give the upper bound for each weakly closed set. Approximating a target weak neighborhood by such cells and positive masses gives the lower bound. The partition supremum equals relative entropy, including measures with endpoint atoms. The argument applies along every convergent typical spectral sequence; a contrary uniform upper would give a contrary sequence. The broader spectral-measure large-deviation literature also treats random eigenvalue excursions. [Gamboa and Rouault, scalar spectral measures](https://arxiv.org/abs/0804.4322) · [Gamboa, Nagel and Rouault, matrix measures](https://arxiv.org/abs/1601.08135)

[증명] Prescribe \(\int t\,d\nu=m,\ \int t^2d\nu=m^2+v\). On the interior branch above, put \(r=m-v/d,\ P(t)=(2-t)(1+r^2-rt)/d\). The unique entropy minimizer has the form
\[
 \nu_v=P^{-1}\sigma+p_v\delta_2,\qquad p_v=1-d/(1-r).
\]
Indeed \(\int(1+r^2-rt)^{-1}\,d\sigma=1\) and its weighted mean is \(r\). These follow from the semicircle transform at \(r+1/r\), with the \(r=0\) case obtained by continuity. Also \(\int(2-t)^{-1}d\sigma=1\); partial fractions give \(\int P^{-1}d\sigma=d/(1-r)\). Hence the normalization and both moments hold. For every competitor, \(\int P\,d\nu=1\) by those two moments, and \(2[I(\nu)-I(\nu_v)]=D(\sigma\Vert P\nu)\ge0\). Equality pins the regular part and leaves only the indicated mass at 2. Integrating \(\log P\) gives \(I(\nu_v)=(1+r^2)/4-(\log d)/2\); integration of the semicircle transform gives \(\int\log(1+r^2-rt)d\sigma=r^2/2\), and its limit at \(r=1\) gives \(\int\log(2-t)d\sigma=1/2\). At \(v=v_*\), \(p_v=p\).

## Direction of the aligned fields

[증명] Conditional on these spectral weights, \(Au=m_n u+\sqrt{v_n}\,w\) with \(w\) a uniform direction in \(u^\perp\), independent of the weights. The sample moments are the two corresponding integrals of \(\nu_n\). Gauge \(x\) to the all-plus spin to write \(h_i=m_n+\sqrt{n v_n}\,w_i\). At admissible fixed \(m,v\), the exponential rate of the positive-row angular event is
\[
 A(m,v)=H(\mu_{m,v})-\tfrac12\log(2\pi \mathrm e\,v).
\]
Here \(\mu_{m,v}\) has density proportional to \(\exp(lh-ah^2/2)\) on the positive half-line with the indicated moments and \(a>0\). At the optimizing spectral weights the sum \(\log2+A(m,v)-I(\nu_v)\) equals the scalar functional at \(v\). In particular subtracting the usual GOE moment cost \(m^2/4+(v-1-\log v)/2\) from \(I(\nu_v)\) gives exactly the supercritical angular cost \(f(v/d-1)\).

For clarity, a shell comparison proves the angular assertion and its strict version. Start with independent \(N(m,v)\) coordinates and condition their empirical mean and standard deviation to within \(\epsilon\) of the specified values. Their centered, normalized direction is independent of the two statistics and is uniform in \(u^\perp\). On the shell the coordinates differ from the fixed-moment spherical coordinates by a common positive scaling \(1+O(\epsilon)\) and a shift \(O(\epsilon)\), so hard lower cutoffs move by \(O(\epsilon)\) and averages of a fixed bounded Lipschitz test change by \(O(\epsilon)\) by Cauchy-Schwarz. The shell probability tends to one. Compare the independent density there with a product truncated Gaussian supported on \([-\tau-O(\epsilon),\infty)\), matching the two moments. Its log-likelihood ratio on the shell differs from \(n A(m,v)\) by \(n\,o_{\epsilon,\tau}(1)\), since only the two moments occur and the precision and linear tilt vary continuously in the interior. Each bounded empirical test which differs by a fixed amount from its target therefore has an additional exponential cost by the bounded-variable Chernoff inequality. The matching lower for open windows follows by instead using a small positive row cutoff and an interior moment shell and applying the law of large numbers. The estimates are uniform on small compact neighborhoods of \(m,v_*\). Large isolated field coordinates do not invalidate the upper because the density ratio is controlled on the actual second-moment shell.

## A test common to every state of the disorder

[증명] Let \(P_B\) project onto eigenvalues in \(B=[2-b,\infty)\), \(b>0\). Fix a frequency \(k\) and tolerance \(t>0\). For sufficiently small **fixed** \(b\), with probability tending to one, every unit direction \(z\) in this subspace satisfies
\[
 \left|n^{-1}\sum_i\cos(k\sqrt n\,z_i)-e^{-k^2/2}\right|<t .
\]
Indeed a uniform unit vector is \(g/\|g\|\) for independent standard Gaussian \(g_i\). The sample norm and the bounded independent cosines concentrate exponentially at any fixed tolerance. Normalizing changes the empirical cosine by at most \(k|1-\|g\|/\sqrt n|\). The map on the unit sphere is \(k\)-Lipschitz. For a Haar subspace of dimension \(j\) a \(t/(4k)\)-net requires at most \((1+8k/t)^j\) vectors, each Haar after the random rotation. Because \(j/n\to\sigma(B)\downarrow0\), the single-direction exponential bound beats the net cardinality. The event is unchanged under every diagonal spin gauge since cosine is even.

For a single tagged configuration set \(z=P_Bu/\|P_Bu\|\) when \(p_n=\nu_n(B)>0\), and \(d_B=\int_B t\,d\nu_n/p_n-m_n\). Its coefficients along \(u,w\) are \(\sqrt{p_n}\), \(d_B\sqrt{p_n/v_n}\). Conditional on \(\nu_n,w\), the remaining component is uniform in their orthogonal complement by the stabilizer of \(u,w\), with norm \(c_n=(1-p_n-p_nd_B^2/v_n)^{1/2}\). In the positive gauge its coordinates times \(\sqrt n\) thus have deterministic shifts
\[
 B_n(h_i)=\sqrt{p_n}\,[1+d_B(h_i-m_n)/v_n]
\]
and a uniform residual. Conditional on the shifts, their cosine average is exponentially concentrated, at each fixed positive tolerance, about
\[
 e^{-k^2c_n^2/2}\,n^{-1}\sum_i\cos(k B_n(h_i)).
\]
In fact project an independent standard Gaussian onto the complement and normalize. Relative to its unprojected version the normalized coordinates have RMS discrepancy \(o(1)\) with an exponentially small probability of exceeding any fixed cutoff, since two removed Gaussian coordinates and the remaining chi norm give the required tails. Bounded independent cosines with arbitrary deterministic shifts then give the claimed concentration. This estimate is uniform in \(u,w\).

## Combining the losses

[증명] At fixed \(v_*\) the measure \(\nu_{v_*}\) has an atom of mass \(p>0\) at 2 and no atom at any interior band endpoint. Take \(k\) as in the statement. Choose the tolerance smaller than \(\delta_k/8\), and then \(b\) sufficiently small both for the common subspace test and for the above predicted cosine at \(\nu_{v_*},\mu_*\) to differ from its \(b\downarrow0\) limit by less than \(\delta_k/8\). This is possible by convergence of the finite-band mass and mean to their endpoint values. Keep \(b\) fixed thereafter. A weak neighborhood of \(\nu_{v_*}\) keeps \(p_n,d_B,v_n\) within any prescribed tolerance; this follows from continuity at the limiting measure for this fixed band. For \(h\) with the stated mean and variance, the changes in \(\int\cos(k B_n(h))\) from small parameter variations are uniform by the moment bound. Unless the field cosine test departs from its truncated-Gaussian mean by a fixed amount, the conditional direction test therefore incurs a strictly positive exponential cost. A departure of the field test already incurs a strictly positive exponential cost by the shell calculation.

Here are the other two parts of the probability bound. Outside any small fixed variance neighborhood of \(v_*\) use the strict variational separation in the scalar spectral bound, applied to those variance slices in its proof. Inside a sufficiently small variance neighborhood but outside the given spectral-measure neighborhood there is a strict gap from \(\log2+A(m,v_*)-I(\nu_{v_*})\). Otherwise compactness would give a sequence with \(v\to v_*\), limit outside an open neighborhood of \(\nu_{v_*}\), and entropy cost no larger than the minimum by lower semicontinuity. This contradicts uniqueness. The spherical rate \(A\) is continuous locally. Compactness and the finite-partition bounds give this gap uniformly over the shrinking energy and margin tolerances. Inside both neighborhoods the preceding field/residual alternative gives a loss relative to the unrestricted angular event, uniform on sufficiently small neighborhoods. Taking the minimum of the three positive losses gives \(\eta_e>0\). Multiply the single tagged-spin probability by \(2^n\) on the common event, apply Markov and discard atypical disorders in probability. Since \(0\le n^{-1}\log(1+Z)\le\log2+o(1)\), the same local upper holds in mean. The argument conditions a GOE typical event before undoing the independent diagonal. [Fixed-variance spectral upper](../spectral/)

[증명] One can also see why a separating cosine exists close to \(e_c\) without checking a frequency at every depth. For \(e\) sufficiently close above \(e_c\), the unique scalar maximizer has \(v_*>d\) and \(v_*\to d_c\); this follows from the derivative of the unconstrained variance rate at \(v=d\), the zero derivative of \(f\) there and strict local convexity. Thus \(1-dm/v_*<0\) since \(m_c>1\). The random variable \(B(H)\), \(H\sim\mu_*\), has a truncated Gaussian density with a finite nonzero left endpoint and a positive density just inside it. Its symmetrization has jumps at the two opposite endpoints, so cannot have a Gaussian density. Convolution with an independent Gaussian preserves this distinction since its characteristic function has no zeros. Even characteristic functions are cosine transforms; some finite frequency separates the two laws at each fixed such energy. This gives strictness pointwise. No energy-uniform loss of order \((e-e_c)^3\) follows from this argument.

## Reproduction and remaining issue

[구간산술 인증] The inner scalar stationarity equation in the verifier enforces the fixed mean. The outer equation in \(s=v/d-1\) is increasing since the moment-matched variance decreases with its Gaussian precision \(a=1+s^2/[d(1+s)]\). Two nested bisections use real balls; the complex normal CDF evaluates the characteristic function of the truncated normal. A separate quadrature integrates the row characteristic function directly on the half-line and recovers the atom and two moments from the angular density. The strengthened .75 cosine discrepancy of at least .034 fails when computed.

    python3 -B active-goal/directions/verify.py
    python3 -B active-goal/directions/direct.py

[증명] The common direction test supplies a necessary disorder condition. A count lower bound that realizes the constrained optimum and a matching upper are still needed to identify the actual quenched exponent.
