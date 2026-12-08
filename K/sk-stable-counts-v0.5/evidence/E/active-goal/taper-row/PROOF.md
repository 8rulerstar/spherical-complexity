# Row entropy for arbitrary signed spectral moments

[증명] Let the two spin marginals have separately prescribed means \(m_i\), variances \(v_i>0\), and positive-field cutoffs \(b_i\). Let \(T_i\) be the Gaussian exponential tilt on \([b_i,\infty)\) matching these two moments, and \(G_i=N(m_i,v_i)\). Throughout, parameters vary in a sufficiently small compact neighborhood of the critical SK row, on which both truncated precisions are positive. All constants below are uniform on that neighborhood. The means and variances of the two replicas need not agree.

For the sign overlap \(q\), write \(\pi_s=(1+sq)/2\), \(s=\pm1\). If \(W_1,W_2\) are the mixed spectral moments of orders one and two, define
\[
 l_i=W_1-m_i q,\qquad w=W_2-(m_1+m_2)W_1+m_1m_2q .
\]
With centered aligned fields \(f,g\) of the two spins, the unsigned pooled means vanish, their marginal variances are \(v_1,v_2\), and the pooled expectations of \(s f,s g,s f g\) are \(l_1,l_2,w\). In particular the two block means in block \(s\) are \(sl_i/(1+sq)\). These identities follow from \(u_i^t A u_j=W_1\) and \((Au_i)^t(Au_j)=W_2\) for the symmetric full GOE, using the common site sign \(s\) between the two aligned field gauges.

Set \(A_i=H(T_i)-\frac12\log(2\pi\mathrm e v_i)\). At interior targets, the conditional probability that both spin rows satisfy their cutoffs, conditional on the above marginal and mixed moments, obeys
\[
 \mathbb P_{\rm frame}(\text{both cutoffs}\mid m_1,v_1,m_2,v_2,q,W_1,W_2)
 =\Theta(1)\exp\{n[A_1+A_2+I_G-I_T]\}.
\]
Here interior is restricted to a fixed neighborhood of the product for the uniform prefactor, and \(n\) is sufficiently large with integer block sizes. There are seven scalar **row** constraints. With \(r=|q|+|l_1|+|l_2|+|w|\), the two entropy costs satisfy, uniformly,
\[
 I_G-I_T=O(r^4),\qquad
 I_\nu=\frac{l_1^2}{2v_1}+\frac{l_2^2}{2v_2}+\frac{w^2}{2v_1v_2}+O(r^4),
 \quad \nu=G,T .
\]
Replacing \(r\) by \(|q|+|W_1|+|W_2|\) only changes the uniform constant. No assumption about concentration of the signed measures at the upper spectral edge is used.

## Conditional density and the entropy saddle

[증명] Standardize the two spin gauges by taking real arrays \((f_i,s_i g_i)\). Fix their sums on each of the two sign blocks and the three entries of their pooled Gram matrix. After subtraction of their block means, the residual pair has given Gram and lives in the orthogonal complement of the two block-constant vectors. An independent Gaussian array with this conditioning gives a Haar frame with this Gram. This follows from the left-orthogonal invariance of its residuals; the two Gaussian variances may differ because the fixed Gram makes their original Gaussian density constant. It is precisely the row angular distribution conditional on the exposed spin data by rotational invariance. The statistic consisting of four block means and three Gram entries is related by a nonsingular linear change and constant shifts to sums of
\[
 X=(f,g,f^2-v_1,g^2-v_2),\qquad sY=s(f,g,fg).
\]
Use the unnormalized sums for densities, with target \(n(0,0,0,0,l_1,l_2,w)\). For each single row, the log density ratio of \(T_i\) to \(G_i\), on the allowed half-line, is quadratic in that row. On the seven constraints its pooled sum is exactly \(-n(A_1+A_2)\), since its expectation under the tilted row is the relative entropy to \(G_i\). Off the half-line the numerator vanishes. By disintegration, the conditional probability of the gates equals \(e^{n(A_1+A_2)}\) times the ratio of the two statistic densities. The identity holds for positive definite residual Gram and at targets with continuous densities; the Gaussian-dominated local density proof below gives this regular version. This is an identity before spectral integration or counting pairs and applies under a finite Jacobi gate or a pinned spectrum.

[증명] For \(\nu=G,T\) use the product of the two corresponding centered marginals. Its local logarithmic generating function at a fixed sign frequency is
\[
 K_\nu(q,U,V)=\sum_s\pi_s\log E_\nu \exp(U^tX+sV^tY).
\]
The cost is its Legendre transform at \((0,l_1,l_2,w)\), with four unsigned and three signed coordinates. The Hessian at the zero tilt and \(q=0\) is block diagonal. The unsigned block is positive definite by polynomial independence on an open set. The signed block is \(\operatorname{diag}(v_1,v_2,v_1v_2)\) for both reference laws. All seven features have zero mean in both blocks, so \(I_\nu(q,0,0,0)=0\) for all small \(q\); no pure or mixed quadratic involving \(q\) occurs. The covariance is uniformly positive on a compact neighborhood, and the generating functions and their derivatives are uniformly analytic in a fixed tilt neighborhood thanks to the uniformly positive Gaussian precision. The implicit function theorem supplies the unique local dual tilt; it achieves the global entropy minimum because exponential change of measure leaves a nonnegative relative entropy for every other feasible law, with equality precisely at the tilted product-site laws in the two blocks. There are no other row branches at these moment targets. Exchanging the two block labels shows
\[
 I_\nu(-q,-l_1,-l_2,-w)=I_\nu(q,l_1,l_2,w)
\]
even for distinct marginals. All total third derivatives vanish at the origin. Taylor's formula and uniform fourth derivatives give the claimed remainder in every direction. This proves the product identity and the local supremum statement without restricting the angular supremum to exchange-symmetric empirical laws.

[증명] An optional computable fourth coefficient is available along \((q,l_1,l_2,w)=t(q_0,c_1,c_2,c_3)\). Let
\[
 B=(c_1/v_1)f+(c_2/v_2)g+c_3fg/(v_1v_2),\quad
 V_X=E[XX^t],\quad d=q_0 E[XB]+E[XB^2]/2 .
\]
Then
\[
 [t^4]I_\nu=\tfrac12d^tV_X^{-1}d-q_0 E[B^3]/6
 -(E[B^4]-3E[B^2]^2)/24 .
\]
Indeed the leading signed multiplier multiplies \(tB\), the unsigned one is \(t^2 U\), and the cubic correction to the signed multiplier cancels by stationarity. Expanding \(K\) and maximizing its negative in \(U\) gives the formula. All required single-coordinate moments stop at degree four.

## Uniform finite-size factor

[증명] Under the matching exponential tilt the centered sum density at zero is
\[
 (2\pi n)^{-7/2}(\det K''_\nu)^{-1/2}(1+o(1)),
\]
uniformly on a sufficiently small compact moment neighborhood. To check the required local limit, use the coordinates of the four separate block means and three pooled quadratic features. For a Fourier vector the phase in block \(s\) is a real polynomial \(a_s f+b_s g+c f^2+d g^2+s kfg\). At least one block sees a coefficient vector with norm at least a constant fraction of the full frequency norm. The tilted row density on its full plane or quadrant is a positive definite Gaussian times a normalization factor, uniformly bounded above with a Gaussian envelope on the compact tilt domain.

For a block coefficient norm \(R\) large, its characteristic function has modulus at most \(C R^{-1/4}\). If the quadratic Hessian has norm at least \(R^{1/2}\), integrate along an eigendirection for its largest absolute eigenvalue, applying the one-dimensional second-derivative oscillatory estimate on each line. It follows directly by removing where the linear phase derivative has magnitude below \(R^{1/4}\) and integrating by parts on the remaining at most two intervals. The total variation and supremum of the Gaussian amplitude on a line, with any quadrant restriction, are bounded by \(C e^{-c z^2}\) in its transverse coordinate \(z\), since a Gaussian slice increases and then decreases and the allowed set is an interval. If the Hessian is smaller, on the ball of radius \(R^{1/8}\) the derivative along the direction of the linear part has magnitude at least \(R/3\) and is monotone along each line. The one-dimensional integration by parts estimate bounds the integral by \(C/R\); the omitted Gaussian tail is exponentially small. Compact annuli of nonzero frequencies have a uniform contraction for the product of the two block characteristic functions, since a nonconstant real polynomial on an open set cannot equal a fixed phase almost surely. Thus the product over all sites is integrable for large \(n\), and Fourier tails outside a small ball contribute exponentially little: on the unbounded portion integrate the polynomial bound raised to the smaller block size, which is a positive fraction of \(n\). In a fixed small neighborhood of zero the aggregate Taylor expansion has uniformly positive covariance, bounded third moments and Gaussian domination. After scaling by \(\sqrt n\), dominated convergence yields the displayed asymptotic density. Exponential change of measure contributes \(e^{-n I_\nu}\). The numerator and denominator have the same power of \(n\), proving the \(\Theta(1)\) factor. The analogous single-row density uses the two features \(f,f^2-v_i\) and gives its own \(\Theta(1)\) prefactor by the same argument. This is a conditional row comparison; the probability of the scalar Jacobi histories and summing over overlaps are separate operations.

## Coercivity outside the small signed-moment neighborhood

[증명] The row correction alone need not be negative; coercivity here concerns the underlying GOE pair count. For equal marginal data, after subtracting the two one-state exponents, that count at specified \((q,l,w)\), \(l=W_1-mq\), has exponent
\[
 F_0=H_2((1+q)/2)-\log2-\tfrac12\log(1-q^2)
 +\frac{mql+qw-vq^2}{1-q^2}
 +\frac{l^2(1+q^2)}{2(1-q^2)^2}-I_T(q,l,l,w).
\]
For a derivation, the exposed GOE two-channel Gaussian means and residual variances are \(m_\pm=m\pm l/(1\pm q)\) and \(v_\pm=(v\pm w)/(1\pm q)-l^2/(1\pm q)^2\). The one-channel cost is \(C(m,v)=m^2/4+(v-1-\log v)/2\). The unrestricted angular entropy is \(I_G=-\frac12\log\det(S/ v)\), where \(S\) is the pooled Gram of the centered pair after subtracting their block means, with the second column multiplied by \(s\). Its diagonals are \(v-l^2/(1-q^2)\), and its off-diagonal is \(w+ql^2/(1-q^2)\). Hence \(\det S=(1-q^2)v_+v_-\). Directly subtracting the channel cost from the angular ratio cancels the log determinants and leaves the formula. This cancellation extends the upper expression continuously across vanishing residual Gram after interpreting the entropy cost by lower semicontinuity. Alternatively one obtains the same upper there from the row-array Gaussian density before conditioning on its quadratic features, using a finite Chernoff tilt for each retained statistic.

To bound \(I_T\) on every feasible target, let \(\alpha_i\) denote the positive quadratic precision of row \(T_i\). The centered row satisfies \(\log E e^{tf}\le t^2/(2\alpha_i)\) for all real \(t\): under every such tilt it remains a truncated normal and its variance is at most \(1/\alpha_i\), as seen by integrating its normal density by parts at the cutoff. Comparing marginal entropies in each block and using the prescribed block means yields
\[
 I_T\ge \frac{\alpha_1 l_1^2+\alpha_2 l_2^2}{2(1-q^2)} .
\]
There is also \(I_T\ge k w^2\) uniformly over all feasible signed cross targets. The centered statistic \(fg\) has a uniformly bounded moment generating function and second derivative near zero; hence \(\log E e^{z sfg}\le C z^2\) for \(|z|\le z_0\). Since \(|w|\le\sqrt{v_1v_2}\) by Cauchy-Schwarz, a sufficiently small fixed multiple of \(w\) is an admissible tilt giving the displayed bound. A convex combination with weight \(3/4\) on the signed-mean bound leaves positive strict losses in both directions since \(\alpha_i>.8\) near the critical row. At \(q=0\) the only positive quadratic term of \(F_0\) is \(W_1^2/2\). Thus for small \(|q|\) there are fixed \(k_0,C_0>0\) with
\[
 F_0\le-k_0(W_1^2+w^2)+C_0q^2.
\]
In deriving this bound, absorb the mixed linear terms in \(|q|(|W_1|+|w|)\) using Young's inequality. At fixed distance outside the signed-moment neighborhood, the full pair contribution is strictly negative for all sufficiently small \(|q|\).

For unequal marginals define
\[
 G=\begin{pmatrix}1&q\\q&1\end{pmatrix},\quad
 H=\begin{pmatrix}m_1&W_1\\W_1&m_2\end{pmatrix},\quad
 K=\begin{pmatrix}m_1^2+v_1&W_2\\W_2&m_2^2+v_2\end{pmatrix}.
\]
Then \(S=K-HG^{-1}H\) and \(I_G=-\frac12\log[\det S/(v_1v_2)]\). Two-column GOE exposure gives \(T=G^{-1/2}HG^{-1/2},\ B=G^{-1/2}SG^{-1/2}\), and the two-column cost \(\mathrm{tr}(T^2)/4+\mathrm{tr}(B-I-\log B)/2\). The expression after canceling determinants, in addition to the spin entropy and \(-I_T\), is
\[
 -\tfrac12\log\det G-
 \tfrac14(\mathrm{tr}(T^2)-m_1^2-m_2^2)
 -\tfrac12(\mathrm{tr}(B)-v_1-v_2).
\]
At \(q=0\) this is again exactly \(W_1^2/2\). On the compact feasible moment set its variation is bounded by \(C[q^2+|q|(|W_1|+|w|)]\); this follows by differentiating the rational trace expressions, whose linear \(q\)-term vanishes at \(W_1=w=0\). The same coercivity follows for separately varying marginals.

For a finite hard-history trial with extra one-state costs \(B_1,B_2\), discarding all later history constraints gives the raw upper \(F_0+B_1+B_2\) relative to the two gated one-state exponents. If \(B_i=o(1)\), this proves exclusion outside every fixed signed-moment neighborhood for sufficiently small \(|q|\) and small perturbations of the critical data. This reasoning is local in spin overlap. Other overlap intervals require the established global raw comparison or an additional estimate.

[증명] In the fixed typical-spectrum formulation the same initial-cost domination applies to a prescribed diffuse matrix spectral law with finite cost. For any fixed finite binning of a typical spectrum the normalized two-column Haar Gram matrices have Wishart rates, independent of the precise eigenvalues inside each bin. Open neighborhoods of a positive-definite set of bin matrices attain their finite-bin lower by positive continuous Wishart densities. Fine enough bins control the initial scalar moments on a uniformly bounded spectrum. Rank-deficient targets can be approximated by mixing with a fixed full-rank product target before taking the open-set limit. Integrating this open-moment lower over the high-probability GOE typical-spectrum event cannot exceed the ordinary GOE upper for the same initial moment window, obtained by its two-column exposure. Refining and shrinking therefore shows that the prescribed spectral cost is at least the ordinary initial Gaussian cost. Consequently, for spectral trials whose single-state spectral entropy above the initial GOE cost is \(o(1)\), the same relative comparison excludes the remote signed-moment targets. A central Haar row prefactor does not by itself give the corresponding fixed-spectrum spectral-weight prefactor. [Pair spectral variational calculation](../pair-spectrum/PROOF.md)

[수치만] For unequal positive-cutoff marginals, three direct seven-multiplier solves were compared with the fourth-order cumulant polynomial. Extrapolation of the scaled exact Legendre differences agrees to within \(6\cdot10^{-7}\) on all three rays. The sign of the row correction itself can be positive even at \(q=0\) with nonzero signed field moments. The Gaussian/raw cancellation above, or the full signed spectral cost, is therefore material. [Independent check](check.py) · [Output](check.log)

## Audit of large signed moments, normalization and bin entropy in the sharp-coefficient proof

[증명] I checked the remote-data normalization in [HAAR.md](../sharp-edge/HAAR.md) as follows. Write \(S_0(m,v,b)=\log2+A_1-C(m,v)\) for the raw one-state count rate at its prescribed moments. On the two individual spectral gates, with typical disorder spectrum, each nonnegative normalized weight is at most \(\exp[n(\log2-S_g+\epsilon)]\) times its raw cutoff indicator. The event that the two initial cross moments are remote can be kept while dropping the spectral gates. After averaging the GOE eigenvalues, the remote contribution to the second moment divided by \(4^n\) is consequently bounded in exponential rate by
\[
 \sup_{m_i,v_i}\{F_0+S_0(m_1,v_1,b)+S_0(m_2,v_2,b)-2S_g\}+2\epsilon .
\]
Here \(F_0\) already contains the spin-pair multiplicity relative to \(4^n\). The moment suprema can be restricted to the initial compact neighborhoods forced by the original gates. At small \(|q|\), signed data outside a fixed ball have \(F_0\le-c\) by the coercivity proof, including at \(q=0\). The difference of single rates tends to zero in the order of limits in [PROOF.md](../sharp-edge/PROOF.md): the gate errors shrink, the single tail action is \(O_M(s^3)\), and the positive margin can be made arbitrarily small. This proves remote suppression under the **joint** disorder average. Dropping the spectrum event in order to deduce the same result for every individual deterministic spectrum would be invalid; that implication is not required for the Paley-Zygmund argument on the joint disorder.

There is a direct boundary check for this remote upper. Condition on the three initial Gaussian entries \(H\) above. In a basis of the \((n-2)\)-dimensional complement of the original spins the remaining two columns are independent across sites, with covariance matrix \(G\) within each site, before applying the fixed orthogonal maps back to the cube. In a reference product with matched Gaussian marginal variances their covariance is instead \(V=\operatorname{diag}(v_1,v_2)\). Subtract the four block means and regulate the pooled Gram in a small box around \(S\). The log density change from \(V\) to \(G\) in these residual coordinates is exactly
\[
 \tfrac{n-2}{2}\log(\det V/\det G)
 -\tfrac n2\operatorname{tr}[(G^{-1}-V^{-1})S],
\]
with \(S\) the empirical residual Gram. This has no singularity at \(\det S=0\). The four Gaussian block-mean densities are explicit, and the original three Gaussian entries have their ordinary Lebesgue density. Their polynomial normalizations do not affect any strict exponential gap. For the tilted positive row product, the density of its block means is bounded by \(C n^2\) uniformly over targets after the convex combination of the two Chernoff tilts used for coercivity. This follows by Fourier inversion on its four linear features; the uniformly nondegenerate tilted quadrant Gaussians have the same integrable-power estimate proved above. Its residual quadratic targets need only be in small boxes when undoing this tilt. Multiplication by the positive single-state likelihood ratio on the matched pooled means and squares recovers the preceding continuous polynomial expression and entropy lower, including on boxes touching singular Gram. This avoids deriving a remote upper by dividing two vanishing densities at a singular target.

For the central spectral disintegration let \(f_{g,5}\) denote the ordinary five-statistic density in the altered Gaussian product, \(f_{0,3}\) the density of the three ordinary Gram statistics, and \(f_{g,1},f_{0,1}\) the two one-column norm densities. At given two column norms 1 and overlap \(q\), the product of the separately normalized one-column density changes gives the **unconditional numerator** \(f_{g,5}(1,1,q,W_1,W_2)\) divided by \(f_{0,3}(1,1,q)\) and multiplied by \((f_{0,1}(1)/f_{g,1}(1))^2\). This is obtained by disintegrating the original two independent Gaussian columns; dividing instead by the *altered* three-statistic density would change the quantity being counted. The Haar frame conditional on its Gram is exactly the original spectral vector pair. The Wishart denominator has the power \((1-q^2)^{(n-3)/2}\), giving the term \(-\frac12\log(1-q^2)\). The five-average density carries \(O_g(n^{5/2})\), the three-average density carries \(\Theta(n^{3/2})\) at zero, and integration of the two free moments at local scale contributes \(O_g(n^{-1})\). The scalar ratio stays bounded for each fixed target. The remaining \(n^{-1/2}\) is precisely the binomial overlap prefactor.

For a fixed finite spectral partition the matrices of unnormalized bin sums are independent Wisharts. Their total Gram remains independent of the Haar-normalized directions. The finite-dimensional density and the partition normalization have no extensive combinatorial factors beyond the reverse-entropy rate. The partition is refined *after* taking the large-system rate. The central prefactor calculation does not cut the eigenvalues into more and more bins with \(n\); it uses directly the five-statistic density. Thus no hidden bin-count entropy or Jacobian cancels the claimed central loss in these steps. This audit checks the signed-moment and Haar normalization components of the conditional lower; the critical whole-overlap certificate and the tapered Jacobi envelope are separate inputs.
