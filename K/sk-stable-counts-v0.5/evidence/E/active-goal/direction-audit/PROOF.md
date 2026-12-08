# Quantitative check of the upper spectral subspace at depth .75

[증명 / 구간산술 인증] A direct reverse-entropy test gives a decrement of \(4\cdot10^{-9}\) and complexity upper \(.042002490586930\). The Pinsker estimate below supplies the probability and shell transfer also used in this refinement. [Sharper finite-band proof](SHARPEN.md) · [Directed comparison](sharpen.log)

[증명] For the local complexity upper in the hollow SK model at \(e=.75\), the direction test gives
\[
 \overline s(.75)\le U(.75)-5\cdot10^{-19}
 <.042002494586929582764 .
\]
Here \(U\) is the one-state angular upper functional. The explicit decrement is a conservative consequence of a common test on the disorder. Its size does not estimate the error of \(U\) as an approximation of the actual complexity. The order of limits is \(n\to\infty\) followed by shrinking the local depth window.

[구간산술 인증] At frequency 2, the limiting cosine of the candidate projection minus the standard normal cosine is below \(-.03365\). For all spectral laws with extra entropy cost at most \(10^{-18}\) in a variance slab of radius \(10^{-5}\), the finite-band parameters change that test by at most .010536 before sampling fluctuations. The directed test fails if its entropy allowance is increased to \(10^{-15}\). [Directed inputs](../directions/coordinates.csv) · [Directed finite-band check](verify.log) · [Optimized spectrum-only upper](../spectral/bounds.csv)

## Variance and spectral entropy separation

[증명] Write \(m=1.5,\ d=.5,\ u_*=v_*/d-1,\ p_*=u_*/(d+u_*)\), and \(f(u)=(\log(1+u)-u+u^2/2)/2\) for \(0\le u\le1\), extended by zero for \(u<0\). In the region \(v\le2d\), the supporting-plane angular upper bound, at the exact saddle tilt, lies below \(U\) by at least
\[
 f(v/d-1)-f(u_*)-f'(u_*)(v/d-1-u_*).
\]
The loss when \(|v-v_*|\ge10^{-5}\) exceeds \(4.26\cdot10^{-11}\). For this comparison it suffices to integrate \(f''(u)=(1-(1+u)^{-2})/2\) over the two intervals of length \(10^{-5}/d\) adjacent to \(u_*\), then apply convexity. The remaining region \(v\ge2d\) has upper bound \(\Sigma-f(1)\) strictly below .001, using \(\Sigma(.75)<.049\) and \(f(1)>.096\). We work with the exact \(u_*\), enclosing it only for the comparison of constants. [Supporting-plane bound](../spectral/PROOF.md)

[증명] For a limiting spectral weight measure \(\nu\) with mean \(m\), variance \(v\) and support in \([-2,2]\), write \(r=m-v/d\) and \(P(x)=(2-x)(1+r^2-rx)/d\). The fixed-variance minimizing spectral law is \(\nu_v=P^{-1}\sigma+p_v\delta_2\), \(p_v=1-d/(1-r)\). Its cost \(I_v\) satisfies \(2[I(\nu)-I_v]=D(\sigma\Vert P\nu)\). In particular, \(P\nu\) is a probability measure. These identities follow by the two moment constraints and the semicircle integrals in the direction argument. If \(I(\nu)-I_v\ge10^{-18}\), the tagged probability incurs this additional cost on top of the fixed-\(v\) functional. Otherwise Pinsker gives \(\|P\nu-\sigma\|_{\rm TV}\le 10^{-9}\), with total variation equal to the supremum over events. [Spectral-measure and sphere derivation](../directions/PROOF.md)

[증명] Fix the band \(B=[2-b,2]\), \(b=10^{-6}\). On its complement, \(P^{-1}\le d/[b(1-|r|)^2]\). Write \(A=d/(1-|r|)^2\). The regular part of \(\nu_v\) in the band has mass at most \(2A\sqrt b/\pi\), using \(\sigma(dx)\le\sqrt{2-x}\,dx/\pi\). Consequently any limiting band mass \(p_B\) satisfies
\[
 p_v-2A10^{-9}/b \le p_B
 \le p_v+2A\sqrt b/\pi+2A10^{-9}/b .
\]
The comparison follows by integrating \(1/P\) off the band against \(P\nu-\sigma\); the factor 2 allows the full variation norm. For a sequence that puts mass at the lower band endpoint in the limit, take weak limits separately of its inside and outside submeasures. Their support can overlap only at \(2-b\). Include the corresponding fraction of this atom in the complement integral, multiplying that singleton by a number in \([0,1]\). The reference semicircle has no atom there. The same bound therefore holds without requiring continuity of the band mass at an arbitrary competitor. The limiting band mean minus \(m\), denoted \(d_B\), belongs to \([d-b,d]\).

## The coordinate test and its probabilities

[증명] For \(k=2\), \(c^2=1-p_B(1+d_B^2/v)\), define \(B(h)=\sqrt{p_B}[1+d_B(h-m)/v]\). A star indicates the corresponding zero-band limiting parameters \(p_*,d,v_*\). For any set of fields at mean \(m\), variance \(v\), Cauchy-Schwarz and the Lipschitz bounds on the cosine and exponential give the deterministic change in the test at most
\[
 2|c^2-c_*^2|+
 2\left(|\sqrt{p_B}-\sqrt{p_*}|
  +|\sqrt{p_B}\,d_B/v-\sqrt{p_*}\,d/v_*|\sqrt v\right).
\]
The band and entropy estimates put \(p_B\) in \([.38944564,.39291539]\) after rounding outward. The displayed error is below .010536. The difference of actual and nominal sample moments in a shrinking shell changes this bound by \(o(1)\).

[증명] For a Haar direction in the band subspace, the empirical cosine of the normalized Gaussian vector differs from its independent-coordinate version by at most \(2|1-\|g\|/\sqrt n|\). The norm threshold .0005 has limiting upper-tail costs at least \(2.49\cdot10^{-7}\) in both directions, by the chi-square Chernoff bounds \((a-1-\log a)/2\) at \(a=(1\pm.0005)^2\). A sample of independent cosines in \([-1,1]\) has probability at most \(2\exp(-n(.001)^2/2)\) to deviate by more than .001. A net of radius .0005 has size at most \(4001^j\) in the \(j\)-dimensional subspace. The semicircle mass of the band is at most \(2b^{3/2}/(3\pi)\), so the net entropy per site is below \(1.761\cdot10^{-9}+o(1)\). Extension from the net costs at most .001 in the cosine average. Thus, with probability tending to one, every unit direction in the band passes the tolerance .004 from \(e^{-2}\). Evenness of cosine makes the event invariant under spin gauges.

[증명] Conditional on the spectral weights and the aligned residual row direction, the projection of the tagged spin on the band, normalized to length one, has deterministic components along the spin and its row direction. In their orthogonal complement its direction is uniform by invariance under their joint stabilizer. Its scaled coordinates are \(B(h_i)\) plus a uniform residual of length \(c\). To replace the residual by independent Gaussians, use the projection of a standard Gaussian onto the complement. The RMS change in the normalized coordinates is at most the error in its projected norm divided by \(\sqrt n\), plus the length of the discarded two coordinates divided by \(\sqrt n\). The discarded norm exceeds \(.0005\sqrt n\) at cost \(1.25\cdot10^{-7}\); the remaining chi norm has the norm costs above in the limit. Their total change costs at most .002 in the cosine average on the complementary event. Applying the independent-cosine bound at threshold .001 adds at most .001. Conditional on the fields, arbitrary shifts are permitted in this Hoeffding bound. Hence the residual fluctuation above .003 has rate at least \(10^{-8}\).

[증명] For the field test use the fixed optimizer's positive truncated Gaussian \(\mu_*\) and the bounded observable \(\cos(2B_*(h))\). On independent samples from \(\mu_*\), a departure of its mean by .003 has cost at least \((.003)^2/2\). In the spherical-row upper bound, one can use this fixed tilted law uniformly in the whole variance slab. Indeed, if its density is proportional to \(\exp(ph-ah^2/2)\), its likelihood ratio against independent \(N(m,v)\) on a moment shell depends only on the two shell statistics. Subtracting \(I_v\) leaves exactly the supporting-plane rate \(A(p,a,v)-f(v/d-1)\) from the scalar proof, which is at most \(U\). Thus the row-test Hoeffding cost subtracts from a valid upper bound without an uncontrolled entropy-continuity error at scale \(10^{-18}\). At relaxed margin use the same exponential density renormalized on the slightly enlarged half-line. Its normalizer and test mean converge to the stated ones as the tolerances shrink. Centering and rescaling to compare the Gaussian shell and sphere perturb the fixed Lipschitz test by \(o(1)\) by Cauchy-Schwarz. Conditioning independent \(N(m,v)\) coordinates on that shell costs zero at exponential scale.

[증명] The predicted cosine differs from \(e^{-2}\) by more than .03365. The allowed common tolerance, finite-band parameter error, row fluctuation and residual fluctuation sum to less than \(.004+.010536+.003+.003=.020536\). In the small spectral-entropy regime, achieving the common event therefore incurs either the row or residual loss. In the complementary regime the spectral loss is at least \(10^{-18}\). Compactness of the pair of inside and outside spectral submeasures on a bounded support and the finite-partition Dirichlet upper bound justify these comparisons in the limit. More explicitly, around each limiting submeasure pair, choose finitely many continuity cuts giving an entropy cost within an arbitrarily small tolerance of \(I(\nu)\). The masses and the moments of the two submeasures determine the projected cosine parameters continuously wherever \(p_B>0\). In the case of large spectral cost use just the total-weight cuts. In the small-cost case use also a weak neighborhood of the submeasures to keep the strict test margins. A finite cover and then a limit over the cost tolerance give the minimum of the uniform losses. The external energy, margin and edge tolerances can be sent to zero after \(n\to\infty\). Taking half the minimum entropy allowance leaves the stated \(5\cdot10^{-19}\). Markov on the common event and the hollow transfer in the spectral proof apply.

## Checks and scope

[구간산술 인증] The checker reads the existing directed enclosures of \(v_*,p_*,c_*^2\) and the signed cosine, then encloses the entire variance slab and all spectral laws with the specified entropy allowance. Increasing that allowance to \(10^{-15}\) makes the same tolerance comparison fail. Run the files from this folder. The directed calculation uses only Python decimal arithmetic and the scalar interval library in E/field.

    python3 -B verify.py

[수치만] An independent half-line quadrature and a semicircle quadrature at the actual fixed band give a band mass .39141665468 and signed test \(-.03374774581\). Re-evaluation with enlarged parameter boxes gives a deterministic error bound of .010563 before rounding. The continuous proof uses the preceding outward enclosure. [Numerical replay](replay.log)

    python3 -B replay.py
