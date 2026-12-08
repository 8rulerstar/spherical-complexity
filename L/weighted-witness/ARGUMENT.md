# A test retaining the common quadratic spectrum

Fix the normalized covariance \(q^2/2+u q^p/p\) at \(p=24,\ u=1/100\), so \(c=1200/1201\) in the original units. At the all-index contact set \(s=u/(1+u), m=2-s,\ r_0=1-s\), and \(z=mu(1+2(p-1)u/p)/(2+pu)\) for the pure field energy. At a typical fixed quadratic spectrum, the marginal shell profile of the weighted proof is \(f(\lambda)=s/[(2-\lambda)(s^2+r_0(2-\lambda))]\) relative to the semicircle \(\rho\). We examine the determinant-cancelled pair test at these marks. The test kernels \(k\) describe the correlation of two directions within each spectral bin. They are unrelated to the disorder matrix.

## Rate for a specified pair of directions

Write \(d=2-\lambda\), \(q=\int f k\,d\rho\), \(I_i=\int d^i f k\,d\rho\) for \(i=1,2\), \(Q=1-q^2,\ K=q^{p-1}\), and set
\[
 v_1=sq-I_1,\quad A_\perp=s-v_1^2/Q,\quad
 B_\perp=I_2-2sI_1+s^2q+qv_1^2/Q.
\]
Consider two directions with the two marginal profiles \(f\) and mixed profile \(fk\). At the two points the aligned projector of the pure gradient has deterministic target equal to the negative projected quadratic gradient. Its planar coordinates pointing towards the other direction are both \(-v_1/\sqrt Q\); the two transverse parts have squared norm \(A_\perp\) and mutual inner product \(B_\perp\). This follows by subtracting \(m\) from the quadratic matrix and projecting off the span of the two points; the two planar tangents have mutual inner product \(-q\). The variance of the pure value is \(u/p\) and that of a tangent gradient coordinate is \(u\), in units multiplied by \(N\).

The symmetric planar covariance of the pure values and gradients and their common target are
\[
 D=\begin{pmatrix}(u/p)(1+q^p)&uK\sqrt Q\\
 uK\sqrt Q&u[1-q^p+(p-1)Qq^{p-2}]\end{pmatrix},
 \qquad b_0=(z,-v_1/\sqrt Q)^\top .
\]
Taking the joint Gaussian jet density divided by the two marginal densities gives log rate
\[
 G=p z^2/u+v_1^2/(Qu)-b_0^\top D^{-1}b_0
 -\tfrac12\log(1-K^2)+(K B_\perp-K^2 A_\perp)/(u(1-K^2)).
\]
The log determinant here comes from \(N-2\) independent transverse Gaussian pairs. The finite-dimensional planar normalizers cost zero on this scale. The antisymmetric planar target is zero. A specific correlation profile therefore contributes
\[
 {\cal V}(k)=G+\tfrac12\int\log(1-k^2)\,d\rho .
\]
The last term is the probability cost of the two directions in their common spectrum. Conditional on their bin masses, the scalar products of the independent unit vectors within bins have densities proportional to \((1-t_i^2)^{(n_i-3)/2}\). Integrating over a small box about prescribed \(t_i\) gives the sum of the corresponding bin log costs. Quantile-typical spectra have bin ranks \(n_i/N\to\rho_i\); the error in the first two mixed spectral moments is bounded by the test-polynomial oscillations times the total masses. The bin masses of each direction may range over their entire relative marginal shell, which has been divided out in the weights. The required signed moments remain close to target for sufficiently fine fixed bins and small shell tolerances. For continuous \(k\) bounded away from \(\pm1\) the bin costs converge by uniform continuity. When \(|k|\) reaches 1 at the spectral edge with integrable log cost, first replace \(k\) by \((1-\epsilon)k\). Dominated convergence and continuity of the finite jet cost when \(|q|<1\) recover the stated lower rate.

## Which weights a positive value obstructs

For an all-index inverse-density, inverse-determinant weighted count with generous fixed \(C^3\) and determinant cutoffs as in spherical v2, \({\cal V}(k)>0\) implies a positive exponential contribution to its normalized second moment. The count here uses this marginal profile and no additional joint mark. The one-point inverse jet-density and inverse determinant cancel their Rice factors, and the remaining shell and energy densities normalize to one before imposing the acceptance gates. Thus the mean is at most one (and tends to one with the corresponding single-point cutoffs). A positive second-moment exponent gives the same lower bound on the exponent of the normalized second moment. A poor raw remote upper on its own would not prove this conclusion. The following argument explains why the determinant cutoff can be retained.

For \(|q|\) in a compact interval inside \((-1,1)\), the two-point pure jet covariance is uniformly nondegenerate. As in the single-point calculation the conditional mean coefficient has norm \(O(\sqrt N)\); tensor-net Gaussian tails give a common \(C^3\) bound with probability \(1-o(1)\) for a sufficiently large fixed cutoff, uniformly in accepted directions and energy targets. In the common transverse subspace the unshifted ambient pure Hessian at either point is independent of both jets. Indeed differentiating the pure covariance contracts two transverse vectors against the opposite direction in a value covariance, and one such contraction still vanishes in a first-derivative covariance. Its compression is an independent marginal GOE for that point, with the same variance as at a single point. The quadratic minor is fixed. The two Hessians need not be independent.

For one full Hessian under the joint jet law, its least absolute eigenvalue passes the \(N^{-3}\) cutoff with probability \(1-O(N^{-1})\), uniformly at those overlaps. To see this, let \(v,w\) be the directions, let \(a=(v-qw)/\sqrt Q\), and consider in the standard Gaussian coefficient space of homogeneous degree \(p\) the tensor polynomial
\[
 B_v(x)=\tfrac12(a\cdot x)^{p-2} x^\top(I-vv^\top)x .
\]
Its coefficient tensor has Hilbert norm at most \(\sqrt{N-1}/2\) by symmetrization. The value and first jets vanish at \(v,w\) since \(p\ge4\). On the tangent space at \(v\) its spherical Hessian is \(Q^{(p-2)/2}I\). Thus the Gaussian coordinate along its normalized tensor survives joint conditioning and, independently of all remaining coefficients, shifts the Hessian at \(v\) by a scalar normal of standard deviation at least a constant times \(1/N\). Here the tensor coefficient scale is \(\sqrt{u/(pN)}\). The Gaussian density bound times \(N\) intervals of length \(2N^{-3}\) gives the claim; repeat at \(w\).

Interlacing and the \(C^3\) bound compare the full normalized log determinant clipped at \(N^{-3}\) to that of its common transverse minor with error \(O(\log N/N)\). The minor equals a fixed compression of the quadratic matrix plus independent marginal GOE minus the scalar radial shift \(m'+p z'\) for the perturbed quadratic mark and pure value in normalized units. Its unshifted law is independent of both marked energies at fixed directions. For fixed clipping threshold \(\eta>0\) the log trace of the minor converges to the shifted semicircle potential clipped at \(\eta\), by the typical-spectrum comparison in spherical v2 with rank-two compression. The error from the lower clipping scale \(N^{-3}\), averaged over the fixed energy density at the point, is bounded by \(2\eta\|\mu\|_\infty/p\) per eigenvalue using \(\int_{-\eta}^{\eta}\log(\eta/|t|)\,dt=2\eta\). Taking \(N\to\infty\) then \(\eta\downarrow0\) proves that the prescribed determinant tolerance holds with probability \(1-o(1)\) on average over the two independent energy windows, uniformly in the indicated directional cells. A union bound suffices for both points. The joint density lower for these windows has an arbitrarily small error in \(G\), since the symmetric and antisymmetric jet costs are continuous on the compact overlap neighborhood. Hence the marked Rice integral still has the stated pair lower exponent. Shrinking fixed positive window widths comes after the volume limit.

In particular a positive numerical enclosure for the expression at a single trial proves failure of the plain bounded-second-moment comparison for those weights. This statement concerns an auxiliary weighted count; it gives neither a quenched upper nor a quenched lower for the unweighted problem. Its sign persists for sufficiently close positive-depth tapers converging weakly to the contact profile, once the test correlation has been shrunk by a fixed arbitrarily small factor and the one-direction moments converge. The per-bin cost then depends only on the fixed continuous correlation, and its three mixed moments converge by weak convergence. It applies to sufficiently fine shells and to cutoffs as specified here. Further selection of pairs or individual roots may change it.

## Trial for independent integration

Take \(a=795,\ b=-1141,\ c_2=47398\) as exact integers. Write \(D_0=d(s^2+r_0d)\), \(N_0=s^4(a+b d/s+c_2 d^2/s)\). Set \(k=2N_0/[D_0+\sqrt{D_0^2+4N_0^2}]\). Then \(1-k^2=2D_0/[D_0+\sqrt{D_0^2+4N_0^2}]\). Its log cost is integrable. For the half-entropy one can use
\[
 \tfrac12\left[\log2+\tfrac12+\tfrac12r_0^2-
 \int\log(D_0+\sqrt{D_0^2+4N_0^2})\,d\rho\right].
\]
This uses \(\int\log(2-\lambda)\,d\rho=1/2\) and \(\int\log(1+r_0^2-r_0\lambda)\,d\rho=r_0^2/2\), by the semicircular cosine series. The trial's overlap is determined by integration. The decimal overlap used to select its coefficients does not constrain the independent verifier.
