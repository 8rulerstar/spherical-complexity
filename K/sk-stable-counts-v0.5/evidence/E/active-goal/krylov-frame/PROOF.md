# Finite GOE frame for a pair of scalar Lanczos paths

[증명] Fix \(K<\infty\). Let the unit spin directions be \(u_i\), the normalized field residuals \(w_i\), and \(A u_i=m_i u_i+\sqrt{v_i}w_i\). On a small neighborhood of the independent pair the self parameters \(s=(m_1,v_1,m_2,v_2)\) stay in a fixed compact with \(v_i>0\); the cross Gram data are
\[
 \xi=(u_1^{\mathsf T}u_2,u_1^{\mathsf T}w_2,
       u_2^{\mathsf T}w_1,w_1^{\mathsf T}w_2).
\]
For each scalar Lanczos path starting at \(u_i\), write \(d_{i,j}\) for the diagonal at level \(j\), with \(d_{i,0}=m_i\) and \(j=1\) corresponding to \(w_i\). Under the original full GOE law, condition on both columns \(A u_i\). For sufficiently small \(|a|\) and \(\|\xi\|\) there is a real analytic function \(\Psi_K(s,\xi,a)\) such that
\[
 \log E\!\left[\left.
  \exp\{na\textstyle\sum_{i=1}^2\sum_{j=1}^K d_{i,j}/2
                        -nKa^2/2\}\right|Au_1,Au_2\right]
       = n\Psi_K(s,\xi,a)+O_K(1).
\]
The error is uniform on a sufficiently small compact parameter neighborhood. For the deterministic frame described below with its Gaussian entries zero and its radial innovations one, put \(L_K(s,\xi)=\tfrac12\sum_{i,j}d_{i,j}^{\rm det}\). Then
\[
 \Psi_K(s,0,a)=0,\qquad
 \Psi_K(s,\xi,a)=aL_K(s,\xi)+O_K(a^2\|\xi\|^2).
\]
At \(\xi=0\) all gradients in the row-moment data vanish. The constants can depend on \(K\); this suffices for taking \(K\) fixed before \(e\downarrow e_c\).

## Conditional law and exact finite-dimensional coordinates

[증명] Let \(U=[u_1,u_2]\), \(H=AU\), \(P=U(U^{\mathsf T}U)^{-1}U^{\mathsf T}\). With \(H\) fixed the conditional mean is \(M=AP+PA-PAP\), and \(A-M\) is an independent GOE of scale \(1/n\) on \(U^\perp\), zero on \(U\). This follows by an orthonormal change of basis and independence of the Gaussian coordinates in the lower principal block. For evaluation in a Gram chart take the positive-diagonal Gram-Schmidt coordinates of \(u_1,u_2,w_1,w_2\), real analytic near \(\xi=0\). Realizability imposes \(u_1^{\mathsf T}H_2=u_2^{\mathsf T}H_1\). An analytic extension off this constraint is given by \(C+C^{\mathsf T}-(PC+(PC)^{\mathsf T})/2\), where \(C=H(U^{\mathsf T}U)^{-1}U^{\mathsf T}\). It equals \(M\) on admissible data. Its range lies in the four-dimensional initial span.

[증명] Start a block frame on \(U^\perp\) with the QR basis \(E_0\) of \((I-P)[w_1,w_2]\). At level \(j=0,\ldots,K-1\) the diagonal \(2\times2\) block \(B_j\) has independent entries \(N(0,2/n)\) on its diagonal and \(N(0,1/n)\) off the diagonal, subject to symmetry. For \(j<K-1\) the lower neighboring block is the upper triangular matrix \(R_j\) with independent innovations
\[
 (R_j)_{11}=\chi_{b_j}/\sqrt n,\qquad
 (R_j)_{12}\sim N(0,1/n),\qquad
 (R_j)_{22}=\chi_{b_j-1}/\sqrt n,\qquad b_j=n-2-2(j+1).
\]
The upper neighboring block is \(R_j^{\mathsf T}\). All displayed innovations at all levels are independent. Indeed, after exposing previous levels the unexposed principal compression is a GOE on the remaining dimension, independent of all exposed columns. In a basis starting with the current two directions its outgoing rectangular part has two independent standard normal columns divided by \(\sqrt n\) in \(b_j\) dimensions. Orthogonal projection of column two onto and perpendicular to the normalized column one yields its Gaussian off-diagonal and \(\chi_{b_j-1}\) radius. Conditional on the QR basis, the unresolved GOE principal block retains its law by orthogonal invariance. This gives the induction, for all sufficiently large \(n\) at fixed \(K\).

[증명] Adjoin the two \(U\) coordinates and the mean \(M\) to this finite symmetric block matrix. A scalar vector at level \(j\ge1\) belongs to \(U\oplus E_0\oplus\cdots\oplus E_{j-1}\). Its diagonal through \(j=K\) is thus computed exactly by this finite compression. The last outgoing block is unnecessary. At the reference innovation vector \(z_0\), every \(B_j\) and mixed \(R_{12}\) vanishes and both radial entries in every \(R_j\) equal one. At \(\xi=0,z=z_0\) all residual scalar norms through the recursion equal one after the initial \(\sqrt{v_i}\). Hence the scalar diagonal sum \(L(s,\xi,z)=\sum_{i,j}d_{i,j}/2\) is real analytic jointly on a common neighborhood of \(z_0,\xi=0\) by positive square roots in the scalar recurrence. The conditional probability of an exact breakdown is zero. Elsewhere its magnitude is bounded by \(K\|A\|_{\rm op}\), which suffices for the tail estimate.

## The saddle and the prefactor

[증명] In the finite-dimensional innovations \(z\), form the rate \(I\) by summing \(h^2/4\) for each Gaussian diagonal, \(h^2/2\) for each Gaussian mixed entry, and \((r^2-1-\log(r^2))/2\) for each positive radial entry. On a fixed compact around \(z_0\) the joint density lies between fixed positive multiples of \(n^{p/2}e^{-nI(z)}\), \(p=\dim z\). For a radius \(\chi_{n-c}/\sqrt n\) this follows from its exact density and Stirling's formula, the remaining factor being a bounded multiple of \(r^{-c-1}\). Thus finite dimension losses in the degrees of freedom produce \(O(1)\) in the log integral. The Hessian of \(I\) at \(z_0\) is positive definite and \(I(z_0)=0\).

[증명] Uniformly on a small closed ball around \(z_0\), \(aL-I\) has uniformly negative definite Hessian for sufficiently small \(|a|\). Its unique interior maximizer is analytic by the implicit function theorem. The value minus \(Ka^2/2\) defines \(\Psi_K\). Integrating the upper Gaussian tangent bound and a ball of radius \(n^{-1/2}\) for the lower bound cancels \(n^{p/2}\) exactly up to bounded factors. To justify discarding the rest, the explicit finite list of normal and chi-square variables gives \(\mathbb P(z\text{ outside the ball})\le C_Ke^{-c_K n}\). Near the base row data, \(\|M\|_{\rm op}\) is uniformly bounded since \(\|AP\|\le\|H\|/\sqrt{1-|q|}\). For the residual GOE \(G\), a \(1/4\)-net of its sphere gives \(\mathbb P(\|G\|>t)\le2\cdot9^n\exp(-nt^2/16)\). Therefore \(n^{-1}\log E\exp(n\lambda\|G\|)\le C\lambda+O(1/n)\) for \(0\le\lambda\le1\), by integrating the tail above a sufficiently large constant. Cauchy-Schwarz bounds the contribution outside the ball by \(\exp[n(-c_K/2+C_K|a|)+O_K(1)]\). The local saddle value tends to zero uniformly as \(a\to0\), so the tail is exponentially negligible. The same norm estimate controls the conditional integral on remote empirical row data whenever field gates bound \(\|H\|\) and \(|q|\) is bounded below one. This permits using exponentially unlikely empirical-moment complements in the central comparison.

[증명] At \(\xi=0\) and zero mixed innovations the two scalar paths separate. For arbitrary diagonal and positive radial coordinates on this slice \(d_{i,j}=(B_{j-1})_{ii}\), regardless of \(s\) and the radii. Reflection of the entire second chain, including its spin and residual frame, sends all mixed Gaussian innovations and all four cross Gram entries to their negatives. Positive-diagonal QR is equivariant under this reflection, since conjugation of \(R_j\) by \(\operatorname{diag}(1,-1)\) preserves upper triangularity and positivity. The scalar diagonal values and \(I\) are unchanged. Thus on the zero cross slice the gradient in every mixed innovation vanishes when all mixed entries vanish. The local saddle has \((B_j)_{ii}=a\), positive QR radii one, and mixed innovations zero. Its value \(Ka^2/2\) cancels the pair normalization exactly. Furthermore \(\Psi_K(s,\xi,0)=0\) for all \(\xi\), and differentiating the value at \(a=0\) gives \(L_K(s,\xi)\). Every term of \(\Psi_K-aL_K\) therefore contains \(a^2\); its remaining analytic factor vanishes at \(\xi=0\) and is even under \(\xi\mapsto-\xi\). It is \(O_K(\|\xi\|^2)\). The full gradient in the base moments near the symmetric population is \(O_K(|a|\|\xi\|)\), with Hessian \(O_K(|a|)\). The empirical row concentration and shift integration in the preceding note now give the required bounded factor on the central overlap sum. [Canonical bridge moments](../krylov-concentration/PROOF.md)

## Linear response of every scalar diagonal and squared residual norm

[증명] At criticality \(v=v_c,\ m=2-v\), the two mixed spin-residual inner products are \(\sqrt v\,q+O(q^3)\) and the residual-residual overlap is \(vq+O(q^3)\). The two self means and variances vary by \(O(q^2)\) from \(m,v\). Since \(L_K(s,0)=0\) and \(L_K\) is even in the cross data, its \(q^2\) coefficient only uses the displayed linear slopes. The same reasoning applies to an individual diagonal or to an individual squared residual norm minus one at \(z_0\). We may thus set the mixed products exactly to \(\sqrt v\,q,vq\) with constant \(m,v\). A semi-infinite deterministic block chain at \(z_0\) has the same finite scalar coefficients as the finite compression, through every fixed requested level if sufficiently many layers are kept.

[증명] Exchange of the replicas splits this chain into its symmetric and antisymmetric sectors. To see this when the QR starting basis itself is asymmetric, replace it by the symmetric orthonormalization of the projected \(w_i\) and rotate all subsequent two-dimensional levels by the same orthogonal matrix. At \(z_0\) the block diagonals are zero and the neighboring blocks are identities, so the tail is invariant under this rotation. In each sector use the normalized initial sum/difference of the spins. The diagonal at its initial site and outgoing squared length are
\[
 \alpha_\pm=m\pm\frac{vq}{1\pm q},\qquad
 \beta_\pm^2=v\,\frac{1\pm(1+v)q}{(1\pm q)^2}.
\]
These follow by projecting \(Au_i=m u_i+\sqrt v\,w_i\) in each sector. Its orthogonal residual is in \(E_0\), with zero diagonal and outgoing coefficient one there and at every subsequent residual level. For \(s+s^{-1}=z,\ s\to0\) as \(z\to\infty\), the resolvent of one tagged spin is
\[
 g(q,z)=\sum_{\pm}\frac{1\pm q}{2}\,
      (z-\alpha_\pm-\beta_\pm^2 s)^{-1},\qquad
 g_0=(z-m-vs)^{-1}.
\]
Expanding gives
\[
 \frac{[q^2]g}{g_0^2}=-v^2s+v^2(1-(1-v)s)^2g_0
 =\frac{v^3s^2}{1-s}.
\]
The last equality uses \(g_0=s/[(1-s)(1-(1-v)s)]\). The tagged initial diagonal and squared residual length are exactly \(m,v\). Thus the tagged tail resolvent \(g_1\) satisfies \([q^2]g_1=v^2s^2/(1-s)\). All individual tagged Jacobi coefficients are even under second-spin reflection. At zero overlap their tail diagonal entries are zero and their squared residual lengths are one. Differentiating their continued fraction coefficientwise as a formal series in \(s\) gives
\[
 [q^2]g_1=s^2\sum_{j\ge1}
   \left([q^2]d_j\,s^{2j-2}+[q^2]\beta_j^2\,s^{2j-1}\right).
\]
A coefficient of any fixed order uses only finitely many sites. Comparison shows that each \(d_j\) and \(\beta_j^2\), \(j\ge1\), has \(q^2\) coefficient \(v_c^2\). In particular \(L_K\) has coefficient \(Kv_c^2\). This identifies the linear response of squared residual norms. The normalized pair-tilt lemma above uses scalar diagonals only.

## Implication for the local high-probability lower estimate

[증명] For one spin, after conditioning on its fields, each of the \(K\) scalar diagonals has independent Gaussian law \(N(0,2/n)\) by the one-column form of the same GOE recursion. The normalized one-state product weight has mean one and its thin fixed windows around \(a\) have conditional probability tending to one after tilting. Its raw rate cost is \(Ka^2/4+O(K|a|h_0)\) on those windows. Thus the variance and scalar diagonal choices in the Rayleigh proof extend at fixed \(K\). Choose \(x=2Kv_c^2/(\kappa+2Kv_c^2)\), \(v=2-m+xD\), \(a=-xD/(Kv_c)-D^{3/2}\). The central \(q^2\) coefficient is strictly negative for small \(D>0\); its terms of order \(D\) cancel and the negative term of order \(D^{3/2}\) dominates \(O_K(D^2)\). The strict base quartic persists for small \(D\). Compact and endpoint comparisons use the gated pair weight, and the probability amplification discards the diagonal and moment gates before applying concentration. The resulting quadratic cost coefficient in units of \(D^2\) is at most \(1/[2(\kappa+2Kv_c^2)]\). This argument permits arbitrarily large fixed \(K\), with no uniform radius in \(D\) or \(q\) asserted. Taking \(K\) arbitrarily large after the boundary limit gives \(\Sigma(e)-\underline s(e)=o((e-e_c)^2)\), using the annealed upper bound for the reverse sign. The exact next power remains undetermined. [Window undo, compact comparison and amplification](../rayleigh/PROOF.md)

[증명] An exact rational Taylor-jet check evaluates the signed sector resolvents on a \(6\times6\) rational grid. After clearing denominators the identity is the vanishing of \((1-s)[A^2s-v^2sQ]-v^3s^2Q\), where \(A=v(1-(1-v)s)\) and \(Q=(1-s)(1-(1-v)s)\). Both polynomial degrees are at most five, so the grid suffices. Replacing \(1-s\) in the proposed tail by \(1+s\) fails on the same evaluator. [Exact check](verify.log)

[수치만] A separate real-matrix construction forms both initial constrained columns, puts the symmetric deterministic block matrix on their complement, and runs scalar Lanczos directly through twelve levels. It checks all twelve diagonal and all twelve squared-radius coefficients at three overlaps and tests both signs of the overlap. The maximum error from \(v_c^2\) decreases from .00004682 at \(q=.001\) to .00000293 at \(q=.00025\). [Matrix replay](replay.log)

    python3 -B verify.py
    python3 -B replay.py
