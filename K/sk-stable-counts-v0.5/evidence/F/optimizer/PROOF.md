# Testing the family which attains the scalar spectral optimization

[증명] Fix a typical deterministic semicircle spectrum, including convergence of its endpoints to \(\pm2\), and use an independently Haar-distributed real eigenbasis. The statements about spectral measures below use open neighborhoods which shrink after \(n\to\infty\). In particular an atom in a *limiting* directional measure does not require an eigenvalue to equal 2 at finite \(n\).

[구간산술 인증] At the five requested energies the scalar optimum can be realized at the one-state expectation level. For that same family, both replicas can share a small part of the required upper-edge atom. At \(q=.001\) a feasible joint law with exactly the two optimal field marginals has the exponents below. The last column is its excess over twice the optimum one-state exponent, divided by \(10^{-14}\); each displayed bound is rounded downward. These are lower witnesses for a pair expectation, not estimates of a loss in quenched complexity. At every fixed correlated energy a second argument also forces an exponential second-moment ratio for sufficiently close one-state approximations to \(U(e)\).

| \(e\) | Optimal variance | Spin's upper-edge atom | Limiting \(q^4\) coefficient | Finite-\(q\) pair excess divided by \(10^{-14}\), lower |
|---:|---:|---:|---:|---:|
| .675 | .658219995135454 | .019084312844285 | .032769496361972 | 3.2766257655882 |
| .68 | .662114786823249 | .051225456014558 | .038648884829757 | 3.8646064836538 |
| .69 | .668238324077075 | .111498037488888 | .050635304636236 | 5.0633143537181 |
| .70 | .672171020528421 | .166996436827663 | .062573163575035 | 6.2571486971405 |
| .72 | .673630069489930 | .265969269498266 | .085154370738846 | 8.5153334588691 |

The other three numeric columns are rounded to nearest. [Directed saddle enclosures](saddles.csv) · [Directed pair witness](witness.log) · [Separate two-coordinate quadrature](replay.log)

## One state and two different directional laws

[증명] Set \(m=2e,\ d=2-m,\ s=v/d-1\), and \(f(s)=(\log(1+s)-s+s^2/2)/2\). On the interior optimizing branch the aligned field \(H\) has density on \([0,\infty)\) proportional to \(\exp(\lambda h-\alpha h^2/2)\). With \(t=\lambda/\sqrt\alpha,\ M=t+\varphi(t)/\Phi(t)\), the three equations are
\[
 M=m\sqrt\alpha,\qquad
 v=(1-M\varphi(t)/\Phi(t))/\alpha,\qquad
 \alpha=1+\frac{s^2}{d(1+s)} .
\]
Indeed the derivative of the variance entropy cost at fixed mean is the quadratic tilt \((1-\alpha)/2\), to which \(f'(s)/d\) must be added. At fixed mean, \(v\) decreases strictly with \(\alpha\) by positivity of the Schur complement of the two-moment covariance. On \([d,2d]\) the competition has a unique interior minimizer when \(d<V<2d\) for the precision-one variance \(V\). Below \(d\) convexity excludes a better trial. Above \(2d\) the added cost \(f(1)>f(V/d-1)\) excludes that branch. These hypotheses hold at all the tabulated energies. [Scalar variational problem](../../E/active-goal/spectral/PROOF.md) · [Branch check](../../E/active-goal/band-sectors/PROOF.md)

[증명] Let \(\sigma\) denote the unit semicircle measure and \(u\) a unit spin. The spectral distribution of \(w=(Au-mu)/\sqrt v\) in the residual block \(u^\perp\), solving the Gaussian angular tilt, is
\[
 d\omega(x)=\frac{1}{1-s^2}\frac{2-x}{2+y-x}\,d\sigma(x),\qquad y=\frac{s^2}{1-s}.
\]
The variances of the independent Gaussian angular coordinates in the tilted law are precisely these density ratios. With \(m_{\rm sc}(2+y)=1-s\), this integrates to 1 and its integral against \(1/(2-x)\) is \(d/v\). In the **full** matrix the spin's corresponding spectral measure is
\[
 r=m-v/d,\quad P(x)=(2-x)(1+r^2-rx)/d,\qquad
 d\nu(x)=P(x)^{-1}d\sigma(x)+p\,\delta_2,\quad p=s/(s+d).
\]
For instance write \(z=w_0+1/w_0,\ w_0=m_{\rm sc}(z)\) for \(z>2\). Integrating the rational density of \(\omega\) gives \(G_\omega(z)=w_0(1+s-w_0)/[(1+s)(1-(1-s)w_0)]\). The Schur formula \(G_\nu=1/(z-m-vG_\omega)\) then gives \(G_\nu=w_0[1-(1-s)w_0]/[(1-w_0)^2(1-rw_0)]\), with edge residue \(p\). The full measure above follows either by semicircle boundary values or by the moment variational identity \(2[I(\nu')-I(\nu)]=D(\sigma\Vert P\nu')\ge0\) for every competitor with the same raw moments of orders one and two. Equality fixes the regular part and the remaining mass at 2. [Spectral minimizer](../../E/active-goal/directions/PROOF.md)

[증명] The one-state exponent at these two marginals is \(\log2+A_T-I(\nu)\), with \(A_T=h(T)-\tfrac12\log(2\pi {\rm e}v)\), \(h\) denoting differential entropy, and \(T\) the truncated law. The single Haar angular direction in \(u^\perp\) gives \(A_T\) by the Gaussian frame argument below with one column. The reverse spectral entropy \(I(\nu)=-\tfrac12\int\log(P^{-1})\,d\sigma=(1+r^2)/4-(\log d)/2\) equals \(m^2/4+(v-1-\log v)/2+f(s)\). This proves that the one-state exponent equals \(U(e)\). All proportions and logarithms here use the real matrix normalization.

[증명] One explicit sequence of smooth positive trial densities uses \(1/(P+\epsilon)\) plus a smooth nonnegative bump of mass \(p\) with respect to \(\sigma\) on \([2-\epsilon,2]\). Choose the bump by rescaling a fixed compactly supported smooth bump in the middle of this interval; its height is \(O(\epsilon^{-3/2})\). Correct total mass, mean and second raw moment using three smooth interior bumps with disjoint small supports about distinct points. Their three moment vectors form an invertible matrix by the Vandermonde determinant and small-support continuity; all correction amplitudes tend to zero. The corrected densities \(g_\epsilon\) remain positive and bounded at each fixed \(\epsilon\), and satisfy the three moments exactly. Their reverse-entropy costs converge to \(I(\nu)\) by dominated convergence for the regularization (\(\log P\) is semicircle-integrable), and the bump changes the log integral by \(O(\epsilon^{3/2}|\log\epsilon|)\). Thus \(U\) is also the one-state limit of atomless gates. Optimizing lengths of a Jacobi taper which has the same weak limit faces the pair test below. The small-\(\delta=e-e_c\) taper argument takes the energy and approximation limits in a different order. [Taper order of limits](../../E/active-goal/sharp-edge/FIXED-ENERGY.md)

## Exact edge-sharing pair

[증명] Take \(0<q<p\) and let both tagged spins have spectral law \(\nu\), with mixed spectral measure \(q\delta_2\). Its total mixed moments of orders zero, one and two are \(q,2q,4q\). In orthonormal sum/difference coordinates the two scalar channels are \((\nu\pm q\delta_2)/(1\pm q)\) and are positive measures. In every finite partition with positive semicircle bin masses their bin Gram targets are positive definite. The two-column Gaussian representation gives independent real Wishart bin blocks before normalizing by the total Gram. The exponential cost after normalization is minus half the \(\sigma\)-average of the log determinant of the regular density in the orthonormal coordinates: in a finite partition the quadratic trace terms cancel on summing to the identity, and refining after \(n\to\infty\) gives the integral. The endpoint cell contains the atom and has vanishing base mass on refinement; there is no atom penalty besides the reverse entropy of the regular density. Thus the pair spectral cost minus twice the single cost is \(\tfrac12\log(1-q^2)\). Open finite-bin neighborhoods of these positive definite targets attain the same lower rates upon refinement. [Real bin-Gram derivation](../../E/active-goal/pair-spectrum/PROOF.md)

[증명] In the two aligned gauges let \(x,y\) denote the physical fields centered by \(m\) and let \(s_i\in\{-1,1\}\) be the sign parity of the two spins. Its block weights are \(\pi_\pm=(1\pm q)/2\). The two pooled single marginals must be exactly the centered \(T\); the signed constraints are \(E[s_i x]=E[s_i y]=dq,\ E[s_i xy]=d^2q\). For a block density \(w_s(x,y)\) relative to \(T(dx)T(dy)\) obeying these constraints, put \(D_T=\sum_s\pi_s E[w_s\log w_s]\). The cost of the same seven constraints with two unconstrained Gaussian fields of mean zero and variance \(v\) is
\[
 I_G=-\tfrac12\log\!\left\{\left[1-\frac{d^2q^2}{v(1-q^2)}\right]^2
 -\left[\frac{d^2q}{v(1-q^2)}\right]^2\right\}.
\]
The determinant is the normalized residual Gram after subtracting the two parity-block mean vectors in the coordinates \((x,s_i y)\). The exponent of the indicated pair over twice the single-state exponent has the lower witness
\[
  \Delta=H_2((1+q)/2)-\log2-\tfrac12\log(1-q^2)+I_G-D_T .
\]

[증명] To justify the row lower with full marginal gates, use as reference independent Gaussian vectors in each sign block with the target block means and common positive residual covariance in the \((x,s_i y)\) coordinates. Their residuals, after projection away from the block constants and Gram normalization, give an exact Haar frame in the complement. Under the product of the proposed joint block laws the block means and pooled residual Gram concentrate on their targets. Their relative entropy against the Gaussian reference is \(-2A_T+D_T-I_G\): all Gaussian log densities are quadratic and their integrals depend only on the specified statistics. Change measure on the associated typical sets and use the Gaussian-to-Haar projection. For the strict row cutoff, approximate \(T\) by its quadratic tilt on \([b,L]\) matching the same mean and variance, for \(b\downarrow0,L\uparrow\infty\). The matching parameters converge by the invertible two-moment Hessian, Gaussian domination and the implicit function theorem. Relative entropies and all moments used below converge, and the formula for \(w_s\) enforces the signed constraints also for these approximating laws. At fixed \(b,L\), on arbitrarily tight shells for the sample means and Gram, the normalization changes each coordinate by \(o_{b,L}(1)\) uniformly, so every row stays positive and both empirical marginals stay inside the required open neighborhoods. Under the proposed law the logarithmic likelihood ratios have finite expectation, and the law of large numbers gives the change-of-measure lower bound on the typical sets. The argument is uniform in sufficiently small neighborhoods of the spectral mixed moments: replace \(dq,d^2q\) by their nearby feasible values in the two coefficients below, and use interior Gram continuity. This proves the lower on the pair expectation, including rounding to attainable overlaps. It also applies to the smooth approximants: put the mixed density proportional to \(g_\epsilon\) on a slowly shrinking upper band containing mass tending to \(p\), zero elsewhere, with total mass \(q\). The mixed moments tend to \(2q,4q\); its extra \(\int\log(1-(g_{\rm cross}/g_\epsilon)^2)d\sigma\) tends to zero because \(q<p\) and the band shrinks. Therefore the positive finite-\(q\) witnesses persist for all sufficiently close members of this sequence, or of any such diffuse sequence with the correct limiting moments and cost.

## Returning the raw pair witness to the hollow model

[증명] For the hollow Gaussian matrix, count states on a common event of typical bulk spectrum and spectral edges, with the same open row and directional-law gates on each state. Use fixed tolerances before the size limit, then shrink them. The single expectation exponent equals \(U\), and the table supplies lower witnesses for the pair excess in this normalization as well. To see the upper for the single expectation, add the independent GOE diagonal. The event of a uniformly small added diagonal is independent of the hollow matrix and has probability tending to one. A configuration counted for the latter then passes slightly wider row, energy and directional-law tests in a full GOE matrix with slightly wider spectral tolerances. For the weak directional metric this follows by uniform polynomial approximation on the bounded spectrum and continuity in operator norm of every fixed matrix polynomial. If a finite top band is used, take it in the form \([2-b,+\infty)\) with fixed positive \(b\); the target has no atom at its lower endpoint. Its indicator can therefore be bounded above and below by continuous functions whose target integrals differ by any prescribed tolerance. Use these continuous tests, shrink the matrix and weak tolerances, then reduce \(b\). Eigenvalue cutoffs use nested outer and inner tolerances via Weyl’s inequality. An exact atom-mass test at the single finite-dimensional eigenvalue 2 is outside this assertion. The restricted GOE expectation upper in the scalar variational argument yields \(U\) after shrinking the tolerances. [GOE expectation upper on the common spectral event](../../E/active-goal/spectral/PROOF.md)

[증명] For the lower, begin in GOE at a typical spectrum with the compact, bounded, **positive**-margin one- or two-state lower construction above. Even on this exponentially rare tagged event, we may also require the removed diagonal to be uniformly small at no exponential cost. Here are details of that conditional assertion. For two spins let \(P_0\) project on the span of their unit vectors and the two vectors obtained by applying the matrix to them. The normalized coordinates of all four vectors are \(O_L(n^{-1/2})\), and their four-column Gram has smallest eigenvalue bounded below in the target neighborhood. This follows from \(|q|<1\) and the strictly positive residual Gram. Hence \(\max_j\|P_0 e_j\|=O_L(n^{-1/2})\). The analogous bound for one spin uses two columns. Condition on the tagged spectral coordinates and field vectors; the remaining matrix law is invariant under all orthogonal maps fixing this span pointwise. This follows by conditioning the eigenbasis on its action on the marked eigen-coordinate columns (the images of the tagged spins and their images under the diagonal eigenvalue matrix); its action on the orthogonal complement is still uniformly distributed. All counted gates depend only on the marked quantities and eigenvalues. Given any remaining matrix draw, one may therefore apply an extra independent Haar rotation on \(P_0^\perp\). The contribution to its \(j\)-th diagonal entry involving \(P_0 e_j\) is \(O_L(n^{-1/2})\) by the bounded matrix norm. The other quadratic form, in a uniform direction of \(P_0^\perp\), concentrates exponentially at any fixed tolerance about
\[
  \|(I-P_0)e_j\|^2\,\operatorname{tr}[(I-P_0)A]/(n-\operatorname{rank}P_0)=o(1).
\]
The trace conclusion uses the semicircle bulk and bounded norm. Concentration follows for example by the normalized Gaussian representation and the bounded diagonal coefficients of the compressed quadratic form. Union over \(j\) retains probability tending to one uniformly on the compact gated events. Deleting a diagonal smaller than half the compact margin preserves positivity, and perturbs each finite required weak test, the energy and the field marginals by an arbitrarily small amount. The hollow part of GOE has the target hollow law. This argument transfers the single and pair lower expectations by summing over identical tagged spins and ordered overlaps. It avoids assuming that an unconditioned high-probability diagonal event can simply be inserted into a rare tagged expectation. The statement for hollow matrices concerns the annealed count with the **common typical-spectrum restriction** used for the scalar candidate; it does not assign \(U\) as the one-state rate of a count with that restriction removed.

## A coupling which preserves both entire row marginals

[증명] Center the clipped physical field using \(z(x)=\min(x,7)-E_T\min(x,7)\); set \(C=E_T[xz(x)]>0,\ a_0=d/v\). Under an independent centered \(T\)-pair let
\[
 D(x,y)=a_0[z(x)+z(y)]+a_0^2 z(x)z(y),\qquad
 W=D^2-E[D^2|x]-E[D^2|y]+E D^2,\qquad K=E[xyW].
\]
At \(q=.001\), the joint trial for parity \(s\) is
\[
 w_s=1+q(s-q)a[z(x)+z(y)]+sq\,b\,z(x)z(y)+\tfrac12 q^2W,\quad
 a=\frac{d}{(1-q^2)C},\quad b=\frac{d^2-q^2 K/2}{C^2}.
\]
Because \(W\) has both conditional means zero, every \(w_s\) has integral one and the two marginals of \(\sum_s\pi_s w_s T^{\otimes 2}\) are exactly \(T\). The two signed means are \(q(1-q^2)aC=dq\). The signed product is \(q b C^2+q^3K/2=d^2q\). The code verifies \(\sup|w_s-1|<.09\), hence positivity. For a small perturbation of the target mixed moments, the right sides in the formulas determining \(a,b\) change continuously. The independent spectral and angular constructions therefore describe attainable pairs of the *same* gated configurations.

[구간산술 인증] The directed computation integrates the law of the centered clipped field by Gaussian moment recurrence with its endpoint atom. Since \(u=w_s-1\) is a polynomial of bidegree \((2,2)\) in the two clipped variables, the terms through degree 20 of \((1+u)\log(1+u)-u\) use only scalar moments through 40. The omitted tail is bounded by \(\|u\|_\infty^{21}/(20\cdot21(1-\|u\|_\infty))\). The overspecified lower \(4\cdot10^{-14}\) at .675 fails on the same trial. [Directed program](witness.py) · [Intervals](witness.log)

[수치만] The independent run solves for the two truncated-Gaussian multipliers from integrals over the physical field, using quadrature rather than the Gaussian moment recurrence. A separate direct integral of the covariance and cumulants checks the quartic against all five narrow table enclosures. It evaluates the two conditional expectations of \(D^2\) and integrates \(w_s\log w_s-w_s+1\) directly by tensor quadrature; it does not use the log polynomial or analytic pair quartic. At all five energies the directed and numerical finite-\(q\) values differ by less than \(3\cdot10^{-27}\). This tolerance verifies the sign well inside the independently computed excesses. [Program](replay.py) · [Output](replay.log)

## Local quartic diagnostic

[증명] At the same limiting spectral pair, with the row laws constrained only by their support, signed moments, means and variances, the local profiled coefficient is \(C_4=1/6+I_{G,4}-I_{T,4}\). The scalar \(1/6\) comes from the binomial spin entropy and the Gram denominator. For an independent pair of centered rows of variance \(v\), put \(a=d/v,\ b=a^2,\ H=a(x+y)+bxy,\ \psi(x)=(a+vab)x+(a^2+vb^2)(x^2-v)/2\). Then
\[
 I_4=E\psi(x)^2-EH^3/6-\{EH^4-3(EH^2)^2\}/24.
\]
Indeed the leading signed log tilt is \(sqH\); its pooled linear drift and the one-body projections of \(H^2/2\) require a quadratic one-body compensator \(-q^2(\psi(x)+\psi(y))\). Expanding and optimizing the unsigned tilt gives the formula. [Derivation of the row expansion](../../E/active-goal/chain-curvature/QUARTIC.md) · [Directed calculation](quartic.py)

[증명] The coefficient also applies with the whole row law fixed at each energy. In the previous coupling replace the clip by \(L_q=\log(1/|q|)\) when taking \(q\to0\); center the clipped variable as above. The Gaussian tails make clipping errors in any fixed moment smaller than every power of \(q\), and \(\|w_s-1\|_\infty=O(|q|L_q^2+q^2L_q^4)=o(1)\). On \(|x|,|y|\le L_q\), taking logs gives, through degree two in \(q\),
\[
 \log w_s=sqH-q^2[\psi(x)+\psi(y)+EH^2/2]+O(q^3(1+L_q)^6).
\]
This is also the log density through degree two of the analytic, local moment-only entropy minimizer (positive Hessian at the origin) since the pooled drift from parity weights is the linear one-body part of \(H\), and the conditional expectations of \(H^2\) are quadratic. Both laws attain the same signed and raw moment constraints, so their entropy difference from the moment-only minimum equals their relative entropy, averaged over signs. On the stated box the quadratic relative entropy comparison via \(\chi^2\) is \(O(q^6(1+L_q)^{12})\). On its complement the moment-tilted density and its reciprocal relative to \(T^{\otimes2}\) grow at most as \(\exp[O(|q|)(1+x^2+y^2)]\); the Gaussian tails give \(o(q^k)\) for every fixed \(k\). Thus full marginal fixing leaves \(C_4\) unchanged. The finite-overlap bounds in the table use the separate fixed-clip construction and require no quantified Taylor radius.

## A second-moment obstruction at every fixed correlated depth

[증명] For each fixed \(e_c<e\le P_{\rm SK}\), the scalar optimizing one-state law has a non-Gaussian symmetrized projection on its upper spectral band. The directed profile is unique and incurs a positive exponential one-state cost when forced to pass a common band-coordinate test. At fixed typical eigenvalues let \(T_n\) be the event that *every* unit vector in a sufficiently narrow upper band has empirical cosine within a prescribed tolerance of the standard Gaussian expectation, at a fixed separating frequency. A spherical net of size \((1+2/\epsilon)^{\dim B}\), sphere norm concentration, and Hoeffding for the bounded cosine give \(\Pr(T_n^c)\le e^{-c_e n}\): the fixed band is chosen narrow enough for its entropy to be less than the one-direction tail rate. For a count \(Z_n^*\) restricted to small fixed neighborhoods of the optimal spectral law, row law and two marginal moments, the tagged-spin upper under \(T_n\) gives \(E[Z_n^*1_{T_n}]\le\exp[n(U-\eta_e)]\) for some \(\eta_e>0\). Indeed conditioning on the scalar spectral weights and row, the projection onto the orthogonal complement of the spin and its centered row is uniform. A typical upper-band cosine must then deviate by a fixed amount from that conditional law, which has exponential cost. Near-neighborhood tolerances may be chosen small enough that this cost exceeds their one-body rate error. Both estimates for these gated counts are uniform along typical deterministic spectral sequences. For the total GOE count one can instead retain the typical eigenvalue event explicitly and use the existing integrated off-neighborhood upper together with the same conditional upper on this neighborhood. [Coordinate event and changed row-angle probability](../../E/active-goal/directions/PROOF.md) · [Separation on the entire correlated interval](../../E/active-goal/band-sectors/PROOF.md)

[증명] Let \(0\le Y_n\le Z_n^*\) be an unweighted subfamily with one-state rate \(A>U-\eta_e\) (or a liminf strictly above that threshold). Then \(E[Y_n1_{T_n^c}]/EY_n\to1\) exponentially fast. Cauchy-Schwarz yields
\[
 \frac{E Y_n^2}{(E Y_n)^2}\ \ge\
 \frac{(1-o(1))^2}{\Pr(T_n^c)}\ \ge\ \exp[n(c_e-o(1))].
\]
This excludes an exponential-scale product second moment for any near-optimal regularization with sufficiently small fixed loss at that energy. In particular, it also applies to the explicit diffuse profiles above. It applies to bounded reweightings after any common deterministic normalization with \(\sup Y_n/Z_n^*=\exp(o(n))\). The exponential band failure, rather than just convergence in probability, is essential for this conclusion. The constants are allowed to vanish as \(e\downarrow e_c\). The calculation does not locate the maximizer over \(q\), nor give the true pointwise quenched rate. A local positive trial at the five specific energies is supplied separately above.

## Reproduction

From this directory, with python-flint, mpmath and assertions enabled, run

~~~sh
python -B quartic.py
python -B witness.py
python -B replay.py
~~~

## Larger finite overlaps

[구간산술 인증] The same signed coupling with clip \(B=5\) has the following excess over the product exponent. Both spectral marginals and both full row marginals stay fixed. Each \(q\) in this table is smaller than the corresponding edge mass.

| Depth | Overlap | Lower endpoint (rounded down) | Upper endpoint (rounded up) |
|---:|---:|---:|---:|
| .675 | .01 | \(3.2361823559\,10^{-10}\) | \(3.2361823561\,10^{-10}\) |
| .72 | .025 | \(3.30071527\,10^{-8}\) | \(3.30071534\,10^{-8}\) |
| .72 | .05 | \(5.15286\,10^{-7}\) | \(5.15593\,10^{-7}\) |
| .72 | .075 | \(1.21941\,10^{-6}\) | \(2.92451\,10^{-6}\) |

[증명] Write \(\phi(u)=(1+u)\log(1+u)-u\). If \(1+u\ge a>0\) and \(a\le1\), the error after degree 15 in its expansion is between zero and \(u^{16}/(16\cdot15a)\). Indeed, rescaling the integration variable in the geometric remainder for \(\phi''(u)=1/(1+u)\) gives the remainder \(u^{16}\int_0^1(1-t)t^{14}/(1+ut)\,dt\). The clipped coordinate lies in \([-m-.01,B+.01]\) since \(E\min(X,B)\le EX=0\), and the moment recurrence bounds its absolute value above by .01. The script obtains \(a\) from the outward-rounded polynomial ranges on a \(24\times24\) grid and computes the sixteenth moment under the exact product law. Each trial has its own two-sided assertion and the .075 trial rejects the altered threshold \(3\,10^{-6}\).

[수치만] An independent calculation integrates the logarithm itself on the physical field quadrature, including its clipped upper tail. It lands inside every interval above. Run the two scripts below in this directory. Their logs are larger.log and larger_replay.log. The earlier signed test at \(q=.001\) is retained.

~~~sh
python -B larger.py
python -B larger_replay.py
~~~
