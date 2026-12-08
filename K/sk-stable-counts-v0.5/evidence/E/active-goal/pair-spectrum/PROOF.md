# A global pair test at a prescribed spin spectral measure

[증명] Fix a deterministic bounded spectrum tending to the semicircle law \(\sigma\) with endpoints tending to \(\pm2\), and a Haar real eigenbasis. For each spin \(u=x/\sqrt n\) prescribe its directional spectral measure near \(\nu=g\sigma\), where \(0<c\le g\le C\) is continuous, \(\int g=1\), \(m=\int\lambda g\), \(v=\int\lambda^2 g-m^2>0\). Require its aligned fields to exceed \(b\). These assumptions exclude endpoint atoms in the prescribed law. Here is a variational upper for the log expected ordered-pair count at \(q\in(-1,1)\), with both marginal laws constrained separately and tolerances subsequently shrunk. It is a candidate test for trying finite-history weights; an upper on this conditional expectation alone does not give a lower on the number in a typical sample.

## The two spectral channels

Put \(w_\pm=(1\pm q)/2\), \(t_\pm=(u_1\pm u_2)/\sqrt{2(1\pm q)}\). The two unit \(t\)'s are orthogonal and have disjoint agreement-block supports in the gauge of \(u_1\). In the original basis \((u_1,u_2)\), the limiting matrix of spectral measures has equal diagonals \(g\,d\sigma\), so its off-diagonal is \(h\,d\sigma\), with \(|h|\le g\) and \(\int h\,d\sigma=q\). In the orthonormal channel basis the corresponding limiting matrix is diagonal with entries \((g\pm h)/(1\pm q)\). This follows for every spectral set by polarization; cross-measure symmetry is exact for real symmetric matrices.

Write \(h_j=\int\lambda^j h\,d\sigma,\ j=0,1,2\). The conditional channel means and variances are
\[
 m_\pm=\frac{m\pm h_1}{1\pm q},\qquad
 v_\pm=\frac{m^2+v\pm h_2}{1\pm q}-m_\pm^2.
\]
For the spectral weights of any fixed orthonormal pair, binning the spectrum gives the reverse matrix entropy cost \(-\frac12\int\log\det (d\Omega/d\sigma)\,d\sigma\) for absolutely continuous limiting targets \(\Omega\) of total mass \(I_2\). To verify this, replace the two-row Haar frame by the Gaussian \(n\times2\) matrix divided on the right by the positive square root of its column Gram. On bins of limiting frequencies \(p_j>0\), the unnormalized Gram blocks divided by \(n\) are independent Wisharts. Their density yields rate \(\frac12\sum_j[\operatorname{tr}K_j-2p_j-p_j\log\det(K_j/p_j)]\). The total Gram is independent of the normalized frame and concentrates at identity. Restrict it to an arbitrarily small fixed neighborhood of identity, then shrink the neighborhood to obtain the cost at \(\sum K_j=I\). Refining partitions and compactness of the normalized matrix measures give the upper bound; at nonsingular finite targets arbitrary sufficiently fine bin neighborhoods give the matching spectral lower. For a diagonal target, the two scalar reverse entropy integrals follow directly. Positive semidefiniteness excludes any singular cross component when both specified spin marginals are bounded densities. The lower semicontinuous value is used when a density vanishes. [Background on matrix spectral measures](https://arxiv.org/abs/1601.08135)

## Positive row constraints at fixed spectral weights

[증명] In the exact channel target the residuals \(z_\pm=(A t_\pm-m_\pm t_\pm)/\sqrt{v_\pm}\) are orthonormal and perpendicular to both \(t_\pm\). Conditional on the matrix of tagged spectral weights, the joint residual frame is Haar on that complement by rotational invariance. At finite tolerances the projected means and residual Gram instead converge to the displayed parameters. On interior positive-variance targets Gram orthonormalization makes only a vanishing perturbation in the coefficients; all terms continue from that case. At bounded spectral cost and \(q\) fixed away from \(\pm1\), a zero channel variance cannot occur: bounded density \(0\le(g\pm h)/(1\pm q)\le2C/(1-|q|)\) and unit integral exclude concentration on a point.

In a row of either block write \((X,Y)=\sqrt n(z_{+,i},z_{-,i})\) in the positive gauge. Means are separately zero in each block and the total second-moment matrix is \(I_2\). Both row stability conditions are equivalent to
\[
 C_+: m_+ +\sqrt{w_+v_+}\,X\ge b+\sqrt{w_-v_-}\,|Y|,\qquad
 C_-: m_- +\sqrt{w_-v_-}\,Y\ge b+\sqrt{w_+v_+}\,|X|.
\]
For \(G\sim N(0,I_2)\), any real vectors \(l_\pm\), and symmetric test \(H\) with \(I_2-2H>0\), set
\[
 A_2=-\mathrm{tr}\,H+\sum_{\pm}w_\pm
 \log E[\mathbf1_{G\in C_\pm}\exp\{l_\pm^\mathsf{T}G+G^\mathsf{T}HG\}].
\]
Each such trial upper-bounds the rate of the two row restrictions. For a proof, start with independent Gaussian coordinate pairs, center within each block and orthonormalize the resulting two columns. The Gaussian block means and total Gram of the centered matrix are independent of the resulting Haar frame and jointly typical. Restrict them to an arbitrarily small shell. In independent coordinates the cones are enlarged by \(O(\epsilon)(1+|X|+|Y|)\) to cover the perturbed linear maps on that shell. Block means and total Gram undo the two tilts with per-site error \(O(\epsilon)\). Independence gives the displayed integrals, and their limits follow by Gaussian domination and null cone boundaries. This proof gives a uniform upper on compact interior parameter neighborhoods for fixed trials.

Write \(A_1=H(\mu_{m,v})-\tfrac12\log(2\pi\mathrm e\,v)\) for the matching one-state spherical gate in the interior truncated-Gaussian regime. At \(q=0,h=0\) the optimized two-gate rate equals \(2A_1\). In the two blocks choose independent optimally truncated rows for the original two spins and rotate their centered, normalized coordinates by the sum/difference orthogonal matrix (exchanging the two coordinate roles in the minus block). This satisfies both block means and covariance constraints. Conversely, the two individual Gaussian exponential tilts rotate to allowed \(H,l_\pm\), giving the matching upper. An interior cutoff, shell normalization and shrinking that cutoff give the same exponential lower at the product point. [Spherical row argument](../directions/PROOF.md)

## Three signed spectral moments suffice for an upper

[증명] Relative to twice the one-state conditional annealed exponent, the fixed-\(q\) pair upper is the supremum over the allowed \(h\) of
\[
 H_2(w_+)-\log2-\tfrac12\log(1-q^2)
 +\tfrac12\int\log(1-(h/g)^2)\,d\sigma
 +\inf_{l_\pm,H} A_2(q,m_\pm,v_\pm;l_\pm,H)-2A_1 .
\]
This uses the number of ordered spin pairs and the fixed-spectrum and row upper bounds just derived. Compactness of the moment coordinates, spectral-measure upper semicontinuity and local fixed row trials justify optimizing after covering the possible targets. The dependence on \(h\) outside its log term is solely through \(h_0=q,h_1,h_2\).

For fixed \((h_0,h_1,h_2)\) and any polynomial \(P(\lambda)=c_0+c_1\lambda+c_2\lambda^2\), put \(y(t)=2t/(1+\sqrt{1+4t^2})\). The directional log term is at most
\[
 -\sum_{j=0}^2 c_j h_j+
 \int\left[\tfrac12\log(1-y(Pg)^2)+Pg\,y(Pg)\right]d\sigma .
\]
This follows by pointwise maximization over \(y=h/g\in(-1,1)\). On the interior of the bounded moment body the dual parameters enforcing the three moments exist: the differentiable convex dual is coercive because the target vector has a ball inside that body, with feasible controls bounded uniformly away from \(\pm1\) after a small dilation toward zero. Its Hessian is positive definite by independence of polynomials of degree at most two and \(g>0\). Its minimizing trial gives equality at \(h=g\,y(Pg)\). Controls approaching moment-body endpoints can be handled by the upper for every trial. Thus global overlap tests can use three scalar dual parameters and Gaussian wedge integrals. An implementation still needs uniform control up to large overlaps and the finite-size prefactor before a typical-count lower follows.
