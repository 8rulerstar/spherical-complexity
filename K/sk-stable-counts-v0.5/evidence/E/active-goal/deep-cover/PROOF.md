# High-overlap partners of the Rayleigh-gated state at .755

[증명 / 구간산술 인증] For the [compact quartic row law and Rayleigh gate](../deep-lower/PROOF.md) at \(e=.755\), impose in addition a sufficiently small fixed empirical field-law neighborhood about its one-site law \(\mu\). This costs zero in the one-state exponential rate \(J\in(.00148055,.00148056)\). For \(.98\le |q|\le .9997\), the expected number of stable partners at that overlap conditional on a gated tagged state has exponent at most .001465 in the thin-window limit. It suffices to impose only the partner's row cutoff in this bound. Consequently the ordered-pair exponent is strictly below \(2J\) throughout this range. The same statement relative to the appropriate \(J(e)\) holds for the translated laws on \(.7528\le e\le.755\). Other overlaps require their respective comparisons. [Primary cover](cover.log) · [Independent replay](independent.log)

## Regression conditional on one state

[증명] Use full GOE. Gauge the tagged spin to \(u=\mathbf1/\sqrt n\), and write its fields as \(h_i=\sqrt n(Au)_i\), with empirical mean \(m\) and variance \(v>0\). Set \(w=(Au-mu)/\sqrt v\), and condition also on \(w^t A w=a\). At the target \(m=1.51,\ v\in(.5369999999997,.5370000000000)\), \(a=-.139\), and all \(h_i\) lie in \([b,L]=[.055,8.5]\). For a partner \(t_i=s_i/\sqrt n\) let \(S=\{i:s_i=-1\}\), \(f=|S|/n,\ q=1-2f,\ Q=4f(1-f)\), \(r=m-|S|^{-1}\sum_{i\in S}h_i\). Then \(w^tt=2fr/\sqrt v\), denoted by \(\alpha_0\) in this paragraph. The conditional mean of \(\sqrt n(At)_i\) is
\[
 qh_i+2fr[1+a(h_i-m)/v].
\]
The independent undeformed compression to \(u^\perp\) is a GOE there. Its covariance on the partner column before the Rayleigh condition is \(Q(I-uu^t)+(t-qu)(t-qu)^t\) in physical row units. Conditioning the one scalar Rayleigh value subtracts \(2\alpha_0^2ww^t\). These statements follow from the Gaussian covariance of a symmetric matrix on two fixed vectors.

[증명] Add two independent centered Gaussian rank-one noises of covariance \(Quu^t\) and \(2\alpha_0^2ww^t\). Their coordinate supremum tends to zero in probability uniformly over the bounded field and moment windows, since \(u_i=n^{-1/2}\) and \(w_i=(h_i-m)/\sqrt{nv}\). The noises are independent of the conditioned fields of the partner. Its original stable-orthant probability is thus bounded above by \(1+o(1)\) times the broadened probability with cutoff \(b-\epsilon\) for each fixed \(\epsilon>0\), uniformly in the flip set. The broadened Gaussian is independent row noise of variance \(Q\), plus \((s_i-q)T\) in the unaligned coordinates with one common independent \(T\sim N(0,1/n)\). Send \(\epsilon\) to zero after the disorder-size limit. At the exact target define
\[
 P_s(x;f,r,T)=\Phi\left(
 \frac{s[(1-2f)x+2fr(1+a(x-m)/v)]+(1-s(1-2f))T-b}{2\sqrt{f(1-f)}}\right).
\]
For given \(S,r,T\), the broadened row probability is \(\prod_{i\notin S}P_+(h_i)\prod_{i\in S}P_-(h_i)\). Dropping the partner's other constraints gives an upper.

## Counting flip sets with their actual mean

[증명] Bin \(r\) into arbitrarily small slots. In a slot of center \(r_0\), multiply the factor of a flipped site by \(\exp(\alpha(h_i-m+r_0))\). Undoing this multiplier costs at most \(n f|\alpha|\) times the slot radius. With a positive generating parameter \(z\), summing the weight of all sets of size \(nf\) is at most
\[
 z^{-nf}\prod_i\{P_+(h_i)+z\,e^{\alpha(h_i-m+r_0)}P_-(h_i)\}
\]
times this vanishing rate correction. Freezing the dependence of \(P_s\) on \(r\) also costs a vanishing rate, uniformly here: all parameters and fields range over compact sets, \(f\ge .00015\), and the Gaussian probabilities have a positive minimum on each such compact. Apply Jensen to the logarithms and optimize \(z\). Shrinking the empirical-law gate and auxiliary slots gives the following conditional partner upper for each \(f\):
\[
 \sup_{r,T}\left[
 H_2(f)+(1-f)\log E_\mu P_+
   + f\min_{\alpha\in\mathcal A}\log E_\mu(e^{\alpha(x-m+r)}P_-)
   -T^2/2\right],\quad
 \mathcal A=\{0,.25,.5,1,2,4,-1,-3\}.
\]
Integrating \(T\) uses its Gaussian density and the ordinary supremum bound on compact intervals. Outside them, each probability is at most one before any multipliers. The finite-\(n\) parameters \(m,v,a\) and the relaxed cutoff move continuously in these estimates. Uniformity of the empirical average on the limiting parameter compacts follows from uniform continuity and a finite mesh of continuous test functions; gate the tagged empirical law using this mesh. Under the single-state tilt those gates retain probability tending to one at its saddle. Their presence can be dropped in any other pair upper.

[증명] On \(.00015\le f\le .01\), the direct bound \(H_2(.01)-.35^2/2<0\) applies for \(|T|>.35\). Negative \(T\) gives smaller probabilities at every site than \(T=0\), while paying a nonnegative extra cost. It suffices to test \(T\in[0,.35]\), \(r\in[-7,1.456]\). The verified upper replaces \(\log E_\mu P_+\) by the larger \(-E_\mu(1-P_+)\). The same estimate works for negative overlap by reversing the partner spin, which preserves its aligned fields and Rayleigh value.

## Directed computations

[구간산술 인증] The [primary histogram](histogram.py) encloses the \(\mu\)-masses of 847 bins by midpoint quadrature with the interval bound on the second derivative times the cubed width divided by 24. It normalizes using the sum of the resulting integral enclosures. The calibrated linear multiplier is enclosed by the [single-state certificate](../deep-lower/single.log). A directed Gaussian CDF table on 21,001 points has mesh .001. The [cover](cover.py) subdivides the three coordinates \(f,r,T\). At a bin of \(x\) the positive-block Gaussian numerator increases with \(x\), and the negative-block numerator decreases: \(1-2f+2fra/v\) is positive throughout. At fixed \(x\) these numerators are separately affine in \(f,r,T\), so their extreme values occur at corners. Their denominator is positive and increasing with \(f\). These extrema give a lower bound on the Gaussian positive-block failure and an upper on the negative-block success. For tilted negative-block integrals the monotone exponential factor can be bounded at the appropriate bin edge separately. The primary arithmetic pads every Gaussian argument by \(2\cdot10^{-8}\) before choosing the directed table endpoint; at the tested coordinates the expression has at most 30 binary64 arithmetic operations with input magnitudes below 20, division by a standard deviation greater than .024, and variance uncertainty below \(4\cdot10^{-13}\). Summation has relative guard \(5\cdot10^{-12}\) and absolute guard \(3\cdot10^{-12}\). The [separate verifier](independent.py) does not need these guard estimates.

[구간산술 인증] The independent computation generates a different 1,518-bin histogram by trapezoidal integration of the quartic density, with the second-derivative remainder in Arb. It constructs a 60,001-point Arb normal table of mesh .0004. Every remaining NumPy arithmetic operation, including each level of the binary summation tree, rounds outwards with nextafter. Its Gaussian argument ranges come from an interval enclosure of each corner. Scalar entropy, logarithms, and the final upper use Arb. It independently reconstructs the binary subdivision, verifies sharing of all cut faces, and asserts exactly 5,199 disjoint leaves. The domain is rounded outward from the required rational endpoints. Across the primary and independent calculations the respective largest tile upper bounds are .001464997821 and .001416284821 after upward rounding. At \(f=.01,r=1.253,T=.11955\), direct upper and lower quadrature put the same estimator above .0010422, so a shifted threshold .001 fails. This is a witness against the strengthened estimator claim only.

    python -B histogram.py
    python -B cover.py .00015 .01
    python -B independent.py

The verifiers use python-flint and NumPy, with single-threaded BLAS in the stored runs. [Histogram output](histogram.log) · [Primary tile list](boxes-3-20000-1-100.csv) · [Gaussian and quartic tables](histogram.npz)

## Translation in energy

[증명] Translate to \(m'=2e'\) with \(.7528\le e'\le.755\), keeping \(v,a\) and the centered one-site law fixed. Put \(\epsilon=1.51-m'\in[0,.0044]\). Shift each field, both hard row cutoffs, and its comparison law down by \(\epsilon\). Then \(r\) and \(h_i-m\) do not change. At the translated target the numerator of \(P_s\) is the base numerator plus \((1-sq)\epsilon\). Thus every translated angular integral agrees with the base integral at \(T'=T+\epsilon\); the signed-mean multiplier also agrees. The latent shift cost becomes \(-T'^2/2+\epsilon T'-\epsilon^2/2\). On \(0\le T'\le.35\) the partner estimate increases by at most \(.35\epsilon\). At \(T'<0\) compare the site probabilities with zero shift and use the nonpositive latent cost. For \(T'>.35\) the unweighted Gaussian tail gives \(H_2(.01)-(.35-.0044)^2/2<0\). The translated single-state rate is \(J(e')=J(.755)+.755^2-e'^2\), as follows by translating the normalized row entropy at fixed variance and multiplying by the unchanged Rayleigh probability. Its increment is \(\epsilon(1.51+m')/4\ge.7539\epsilon\). The partner exponent is therefore below \(J(e')\) throughout the full closed energy segment. All margins remain positive there. The translated rate uses the same compact quartic field density described in the [single-state argument](../deep-lower/PROOF.md).

[수치만] [partner.py](partner.py) evaluates the unaveraged logarithm with a Gaussian quadrature, [means.py](means.py) tests two optional signed energy multipliers, and [jensen.py](jensen.py) locates stationary points of the Jensen upper before its global certification. These preliminary computations do not certify the supremum.
