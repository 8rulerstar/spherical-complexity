# The coefficient of the local deficit above the zero-margin SK critical energy

[증명] In the full-cube, zero-margin hollow Gaussian SK count, let \(\Sigma(e)\) be the annealed complexity, and \(\underline s(e),\overline s(e)\) its local high-probability lower and upper exponents. For \(\delta=e-e_c>0\),
\[
 \lim_{\delta\downarrow0}\frac{\Sigma(e)-\underline s(e)}{\delta^3}
 =\lim_{\delta\downarrow0}\frac{\Sigma(e)-\overline s(e)}{\delta^3}
 = \frac{D'(e_c)^3}{6v_c^3}.
\]
Here \(D(e)=V(e)-(2-2e)\), \(v_c=2-2e_c\), and \(V(e)\) is the row variance of a unit-precision normal truncated at zero with mean \(2e\). The disorder size tends to infinity at fixed energy and positive window width, then the window shrinks, and then \(\delta\downarrow0\). This statement only identifies the leading term in the energy-boundary expansion. The typical exponents at any fixed positive \(\delta\), and a formula across the correlated region, remain open. The argument uses the critical whole-overlap certificate of the reference manuscript.

[구간산술 인증] In this normalization \(e_c=0.67213297588087786\ldots\) and the common coefficient belongs to \((14.40609703287438,14.40609703287440)\). These decimal bounds concern the coefficient of the asymptotic expansion. [Directed evaluation and shifted-threshold checks](../spectral/verify.log) · [Independent half-line evaluation and edge-mass control](check.log)

## Choosing a directional law that can be counted

Write \(m=2e,\ v=V(e),\ d=2-m,\ s=v/d-1\). Then \(s>0\) and \(s/\delta\to D'(e_c)/v_c\). Fix \(M\ge2\). Specify a finite Jacobi matrix continued by the free half-line, with initial diagonal \(m\), initial squared bond \(v\), and \(J=\lceil M/s\rceil\) further modified cells. For \(F(x)=1/(1+x)-x/[M(1+M)]\), let \(r_j=sF((j-1)M/J)\). For each such cell set
\[
 K_j=r_j-r_{j+1}+r_jr_{j+1},\quad
 a_j^0=-K_j/(2+r_{j+1}),\quad b_j=1+a_j^0 .
\]
Use diagonal \(a_j^0\) except at the last cell, where it is \(a_J^0-\min(s^5,(1-\sqrt{b_J})^2/2)\), equal to \(a_J^0-s^5\) for sufficiently small \(s\) at fixed \(M\). Denote the spectral density seen from the initial spin, relative to \(\sigma\), by \(g_{s,M}\). For each sufficiently small fixed \(s>0\) it is continuous and positive on the closed bulk with no atoms. Uniformly as \(s\downarrow0\) at fixed \(M\), it satisfies \(g_{s,M}(x)\le C_M/(2-|x|)\) in the open bulk. The last perturbation eliminates the upper edge resonance and preserves strict positivity at the lower edge. The proof uses the forward Jacobi recurrence near both endpoints and a bounded oscillatory transfer product in between. [Density and edge proof](../taper-density/PROOF.md)

The reverse-entropy Jacobi identity gives
\[
 \tfrac12D(\sigma\Vert g_{s,M}\sigma)
 = C_0(m,v)+K_{\rm tail},\qquad
 C_0(m,v)=m^2/4+(v-1-\log v)/2.
\]
For a direct verification the strictly nonresonant finite perturbation has \(g=(\prod b_j)/|Q(e^{i\theta})|^2\), \(x=2\cos\theta\), and its Jost polynomial \(Q\) has no zeros on the closed disk and \(Q(0)=1\). Integrating \(\log Q\) against the semicircle only uses its degree-two log coefficient; this is the displayed sum of Jacobi costs including the initial cell. The tagged mean and variance are exactly \(m,v\) by the two lowest Jacobi moments. The tail action computed by summing the diagonal and squared-bond costs is
\[
 \lim_{s\downarrow0} K_{\rm tail}/s^3
 =\frac16+\frac18\int_0^M(F'+F^2)^2\,dx
 \le \frac16+\frac{9}{8M^3}.
\]
Indeed \(|F'+F^2|\le3/[M(1+M)]\). The last detuning changes the rate by \(O_M(s^7)\). [Reverse-entropy calculation](../chain-curvature/PROOF.md) · [Finite-action calculation](../edge-expansion/TAPER.md)

## Lower and upper estimates in the same limit

[증명] Use this law in the [counting criterion at a typical GOE spectrum](HAAR.md). The candidate one-state rate tends to the positive critical rate, because the row marginal tends to the critical truncated Gaussian and \(K_{\rm tail}\to0\). Its zero-margin rate is exactly \(\Sigma(e)-K_{\rm tail}\) since \(v=V(e)\) is the unrestricted annealed variance optimizer. Work at an arbitrarily small positive margin to use the order-statistic amplification, matching the same mean and variance by a nearby row exponential tilt; its row entropy tends to that of the zero-margin law. All required comparisons at fixed \(e,M\) persist by the compact and local estimates in the criterion. The outcome is
\[
 \limsup_{\delta\downarrow0}
 \frac{\Sigma(e)-\underline s(e)}{s^3}\le\frac16+\frac{9}{8M^3}.
\]
The crucial uniformity before taking \(M\to\infty\) is the spectral envelope and the fixed-dimensional row entropy cancellation, not a uniform prefactor in the matrix size over all trial energies. The near-zero prefactor can depend arbitrarily strongly on \(s\) and \(M\), both fixed while taking \(n\to\infty\). Equivalently there is another derivation using finite Jacobi moments for the innermost chart. [Finite-history derivation](../taper-pair/CENTRAL.md) · [Two-row entropy and prefactor](../taper-row/PROOF.md)

For the opposite bound the [common-spectrum upper](../spectral/PROOF.md) gives \(\Sigma(e)-\overline s(e)\ge s^3/6+O(s^4)\). Taking the infimum over fixed \(M\) in the lower estimate, and using \(\underline s\le\overline s\), proves both limits. In particular \(\overline s(e)-\underline s(e)=o(\delta^3)\). The strictly lower coordinate-based upper relative to the scalar spectrum-only trial at order at least \(D^4\) is compatible with this conclusion. [Fourth-order comparison](../direction-audit/CRITICAL.md)

[증명] The entropy-minimizing abrupt tail with only its diagonal windows and no common-spectrum conditioning has a positive pair branch. Here the target has a different continuous spectral law, and the pair count is restricted to a typical spectrum and two separately prescribed directional laws. Under these restrictions every signed cross measure satisfies the cubic cost estimate even when the two low spectral moments of that measure vanish. This is the distinction needed to compare the proof with the earlier counterexample. [Abrupt-tail obstruction](../chain-curvature/QUARTIC.md)

[구간산술 인증] The critical overlap input was rerun at the bracket containing the actual \(e_c\). Taylor interval arithmetic covers \(|q|\le.1\); 160 directed rectangles cover \([.1,.998]\), and direct counting covers the Hamming ends with a positive margin above .054. Removing a rectangle from the middle cover leaves a gap. Shifting a trial in the same evaluator produces a positive upper above 1.35. [Critical replay](critical_cover.py) · [Run output](critical_cover.log) · [Independent audit of the combined argument](../taper-pair/AUDIT.md)
