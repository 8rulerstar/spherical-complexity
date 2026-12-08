# Two-sided scalar projections and two bulk gradient tests

**[증명]** At the angular optimizer with its atom on a chosen top eigenvector \(z_0\), the necessary event
\[
 |X(z_t)|\le P_6\sqrt{b\,n(t)}+\varepsilon
\]
at every member of any fixed finite list of nested band projections still admits an inexpensive joint Gaussian shift. Here \(t=\sqrt{\ell}\), \(z_t=\Pi_{[2-t^2,2]}u/\|\Pi_{[2-t^2,2]}u\|\), and \(m(t),j(t),n(t),\alpha,R\) have the definitions and limiting spectral conventions in [the one-sided proof](upper.md). \(P_6\) is the pure-six ground-depth constant, and \(\varepsilon>0\) is an arbitrary margin before the volume limit. All assertions here concern the projected tests at these directions. The full band tensor and the supremum event throughout each band are additional constraints.

## Brownian covariance

**[증명]** For \(t_i\le t_j\), write \(m_i=m(t_i)\). The dimension-rescaled post-root-jet covariance of the scalar evaluations is exactly
\[
 b\Big(\frac{m_i}{m_j}\Big)^3D(m_j),\qquad D(m)=1-6m^5+5m^6 .
\]
Indeed \(z_i\cdot z_j=\sqrt{m_i/m_j}\), \(z_i\cdot u=\sqrt{m_i}\); subtract the single value and tangent gradient regressions as in Q's one-sided calculation. Define
\[
 s(t)=\frac{m(t)^6D(\alpha)}{\alpha^6D(m(t))},\qquad
 h(t)=\frac{R\alpha^6D(m(t))}{m(t)^3D(\alpha)},\qquad
 C_0=\frac{R^2\alpha^6}{2bD(\alpha)} .
\]
On \(0\le t<2\), \(s\) increases from 1 to infinity. Conditional on the root jet, the centered \(X(z_t)/h(t)\) has the finite-dimensional covariance \(\min(s_i,s_j)/(2NC_0)\) in the typical-matrix limit. This is a scaled Brownian motion in the variable \(s\). Equivalently, the inverse covariance quadratic form of prescribed normalized mean displacements is that of independent increments. For any absolutely continuous path \(d(s)\) equal to a constant past finite time, one may shift the means by \(-h(t_i)d(s_i)\) with entropy per spin at most
\[
 C_0\left[d(1)^2+\int_1^\infty |d'(s)|^2ds\right].
\]
One can add \(s=1\) as an auxiliary time. At a finite list the exact action before rounding consists of the initial square and the sum \(\sum (d(s_{i+1})-d(s_i))^2/(s_{i+1}-s_i)\); Cauchy–Schwarz gives the bound. At \(t=2\) the evaluation is already fixed by the root energy, and \(h=0\).

**[증명]** This representation also gives a necessary leading boundary condition on any continuous Cameron–Martin path passing both inequalities throughout \(t>0\) without slack. If \(\mu(t)=R m^3+2g j m^2\), then
\[
 \mu/h=s[1+2g j/(R m)],\qquad
 j=O(t^3),\quad s-1\asymp t,\quad
 P_6\sqrt{b n(t)}/h(t)=O(t^{3/2}).
\]
Consequently \(d(s)=1+(s-1)+O((s-1)^{3/2})\) at \(s\downarrow1\). In particular both the value and right derivative are forced to be 1. The constant overshift \(d=\kappa>1\) used for the one-sided certificate violates the lower envelope at small positive \(t\).

## A clipped shift obeying both inequalities

**[증명]** Set \(K(s(t))=\mu(t)/h(t)\) and \(d(s)=\min(K(s),\kappa)\). Since \(j'/m'=t^2\) and \(j/m\le t^2\),
\[
 1\le K'(s)=1+\frac{2g}{R}
 \left[\frac jm+\frac{t^2-j/m}{6-mD'(m)/D(m)}\right]
 \le1+\frac{2g}{R}\frac76t^2 .
\]
The denominators are positive since \(D\) decreases. At all three energies \(K(1)=1\), while \(s(.01)>\kappa\): use
\[
 m(.01)-\alpha \ \ge\
 \frac{.01\,\sqrt{4-(.01)^2}}{\pi(q_*+\beta(.01)^2)}
\]
in \(s\ge(m/\alpha)^6\). Write \(B_1=1+7(2g)(.01)^2/(6R)\). The crossing \(s_*\) therefore occurs at \(t<.01\), and \(\int_1^{s_*}|K'|^2ds\le B_1(\kappa-1)\). For \(K\le\kappa\) the displaced mean is zero. Elsewhere it is nonnegative and equals the old certified mean \(\mu-\kappa h<P_6\sqrt{bn}\). Hence both signs satisfy the envelope for every positive band width, with rate cost at most \(C_0[1+B_1(\kappa-1)]\).

**[증명]** For a finite collection of widths interpolate at their Brownian times, including the auxiliary times \(1,s_*\). The minimum-norm finite interpolation gives a displacement in the span of the residual evaluation features at these times. The interpolation has zero slope on all subintervals after \(s_*\), hence the inducing Gaussian sufficient statistics may be taken entirely from \(s\le s_*\). Every such shifted feature changes the ambient tangent Hessian at the original root by a matrix of rank at most one: the tensor for a pure value gives a rank-one matrix there; its projection on the value and tangent first-derivative features at the root has zero ambient tangent-tangent block. For each fixed finite list the overall rank is bounded by the number of cuts plus the auxiliary times. The Gaussian covariance is unchanged, the spherical shift is unchanged since the root's own jet is fixed, and bounded shifts in tensor norm follow from the entropy bound. Interlacing and the same Wegner/log-integrability argument as in P preserve the determinant rate in the large-volume limit. The Gaussian likelihood ratio concentrates at its entropy per spin, the finitely many inequalities hold with probability tending to one after the shift, and positive energy and tolerance windows allow approximation of the optimizer by the spectral shells in Q. These statements take volume before shrinking the tolerances and before increasing the number of cuts. They are a floor on a projected-test **first moment**.

**[구간산술 인증]** The following are outward bounds. \(A_4\) denotes the certified four-step replica stationary action, not the true complexity. The last column compares to the old constant \(\kappa\) at the fixed positive width \(\ell=10^{-12}\). Its shifted mean is below even the *upper bound* on the negative cap in the sense \(\kappa h-\mu-P_6\sqrt{bn}>0\).

| \(E\) | \(\kappa\) | Displacement cost at most | \(U-C_{\rm bound}-A_4\) exceeds | Old lower-cap violation exceeds |
|---:|---:|---:|---:|---:|
| 1.60 | 1.00166 | \(3.010791\,10^{-8}\) | \(7.69\,10^{-11}\) | \(2.15\,10^{-7}\) |
| 1.63 | 1.00975 | \(9.551016\,10^{-7}\) | \(1.60\,10^{-8}\) | \(7.31\,10^{-6}\) |
| 1.66 | 1.02810 | \(8.382461\,10^{-6}\) | \(4.70\,10^{-7}\) | \(6.20\,10^{-5}\) |

Here \(C_{\rm bound}\) in the difference column is evaluated before the displayed upward rounding. For the positive control \(\mu-\kappa h<P_6\sqrt{bn}\), use [the full interval cover](../../checks/Q/upper_joint.py); the clipping argument then covers the lower side as well. [Brownian slope, costs and actual failed-tilt inputs](../../checks/Q/two_sided.py)

## Two extra typical jets exclude this particular witness

**[증명]** Let \(I_1=[-1.8,-1.5]\) and \(I_2=[-.3,0]\), fixed bulk intervals of the quadratic matrix. For the top eigenvector \(z_0\) use the tangent gradient of the pure-six field. In a typical unrestricted sample,
\[
 \|\Pi_{I_j}\nabla X(z_0)\|^2\ \longrightarrow\ 6b\rho(I_j),\qquad j=1,2.
\]
This follows by independent isotropic Gaussian gradients, conditionally on \(M\). The sign choice of \(z_0\) does not affect either norm. Both nontrivial intervals are outside the active bands of the clipped trajectory.

**[증명]** Put \(r=\sqrt\alpha\). Conditional on the root jet the pure ambient gradient observation target is \(6(E-ga)u-2g(M-aI)u\), with normalized covariance \(6b[I+5uu^\top]\). The cross covariance from \(\nabla X(z_0)\) to this observation in the ambient frames is \(6b[r^5 I+5r^4u z_0^\top]\). After projection on a bulk interval, regression gives a mean of the form \(r^5\Pi_I(CI-2gM)u\) with one common real scalar \(C\). Shifting the field in the residual evaluation features at \(z_t\) for \(t\le .01\) can change \(C\) only. Indeed, the raw covariance of the bulk gradient with \(X(z_t)\) is proportional to \(\Pi_Iz_t=0\). Its root-jet regression correction, after projecting on \(I\), lies in the span of \(\Pi_Iu\). This is also true for the \(t=0\) evaluation. Thus the coefficient of \(M\) survives exactly and is the same in both bins. Apart from finitely many directions, the conditional gradient covariance is \(6b(1-r^{10})/N\) on tangents orthogonal to \(u,z_0\). The shift retains this covariance. Uniform \(O(1/N)\) covariance operator norm and bounded mean give concentration of each bulk gradient norm. On the optimizing directional profile its limiting squared norm is consequently
\[
 6b(1-\alpha^5)\rho(I)
   +\alpha^5\int_I (C-2gx)^2\,\rho(dx)/Q(x).
\]
All limits here can be read for each fixed finite list, using the finite interpolation supported before the crossing as in the preceding proof.

**[증명]** To match both original typical limits one would need both integrals of \(((C-2gx)^2-6bQ(x))\,d\rho/Q(x)\) to vanish. The polynomial has degree at most one since \(4g^2=6b\beta\), while \(Q(x)=\beta(2-x)(k_0+k_0^{-1}-x)\) with \(0<k_0<1\). A nonzero affine polynomial cannot have zero mean under positive densities on two disjoint intervals. Identical vanishing is impossible: \(Q\) has two distinct roots, while \((C-2gx)^2\) has a double root. Continuity in \(C\), and growth of the two integrals as \(|C|\to\infty\), give a positive separation of at least one of the limits from its required typical value. For sufficiently narrow gradient-norm tolerances the two gates thus exclude this particular shift with exponentially high probability in its displaced Gaussian law, including narrow approximating shells. This establishes which extra jet detects this witness. It provides no lower bound on the relative entropy of every alternative joint shift and no numerical decrement for the actual count.

**[구간산술 인증]** At \(E=1.60\) the infimum over all real \(C\) of the larger absolute difference between these two limiting squared gradient norms and their respective unconditioned typical values lies in \((6.9336955740210319,\,6.9336955740210320)\,10^{-9}\). To certify the whole line, integrate \(W_i=\int_{I_i}d\rho/Q,\ X_i=\int_{I_i}x\,d\rho/Q\) by outward analytic quadrature. The two signed differences divided by \(\alpha^5\) are the quadratics \(P_i(C)=W_i C^2-4gX_i C+4g^2[(2+\zeta)X_i-2\zeta W_i]\), \(\zeta=k_0+k_0^{-1}\). Their largest absolute value tends to infinity at either end. At its minimum either \(|P_1|=|P_2|\) or one smooth absolute polynomial has a zero derivative or vanishes. Isolating all real roots of \(P_1\pm P_2,P_1,P_2,P_1',P_2'\) gives ten candidates, evaluated by the same enclosed maximum. The stronger uniform claim \(7\,10^{-9}\) fails at the rational input \(C=2.83225\), giving \(6.9337314978374153\ldots\,10^{-9}\). This number measures the separation detected by a gradient-norm observable; it is not a complexity exponent or an incremental rate cost. [Full-line certificate and computed counterexample](../../checks/Q/bulk_gate.py)
