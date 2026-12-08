# A joint empirical gate on the field and next residual direction

[증명] Work in full GOE, of off-diagonal variance \(1/n\), with equal limiting one-state targets \((m,v,a,t)\), \(v,t>0\). Write the normalized spin, centered field, and residual as \(u_i,w_i,z_i\). They are orthonormal within each tag and satisfy
\[
 Au_i=m u_i+\sqrt v w_i,\qquad Aw_i=\sqrt v u_i+a w_i+\sqrt t z_i.
\]
The complete diagonal contributes an error tending to zero for the preceding energy and stability gates under the transfer used for the original count. The frame calculation here concerns full GOE. We do not assert a diagonal-removal argument for an empirical direction gate imposed on a different disorder model.

## One tag

[증명] In tag gauge let \(U_j=\sqrt n\operatorname{sgn}(u_{1j})w_{1j}\), \(K_j=\sqrt n\operatorname{sgn}(u_{1j})z_{1j}\). Conditional on its fields and scalar gates, the direction \(z_1\) is Haar on the sphere perpendicular to \(u_1,w_1\). Generate it by projecting an iid standard Gaussian vector and normalizing. The projected-away vector has squared norm \(\chi^2_2\); the norm of the surviving vector divided by \(\sqrt n\) tends to one in probability. Both operations change the empirical value of a fixed bounded Lipschitz test of \((U,K)\) by \(o_P(1)\), by Cauchy-Schwarz. The independent coordinates before projection obey the corresponding triangular-array law of large numbers. Thus, if the field empirical law tends to \(\nu\), the joint gate near \(\nu\otimes N(0,1)\) has conditional probability tending to one for any fixed finite list of tests. Taking finite-list accuracy to zero after the dimension limit preserves the one-body exponential rate. The marks themselves are unrestricted on the line.

## Both tags

[증명] Gauge physical coordinates by tag one. At each site let \(s\) be the product of the two spin signs, \(U,V\) the respective centered standardized fields in the tags' own gauges. The four initial columns have row vector \(f=(1,s,U,sV)^T\) in units \(1/\sqrt n\). Their Gram matrix \(G=E[ff^T]\) has consecutive rows \((1,q,0,x),(q,1,x,0),(0,x,1,y),(x,0,y,1)\), where \(q=E s\), \(x=EsU=EsV\), \(y=EsUV\). We assume \(G\) positive definite. The shared Gaussian symmetry forces
\[
 d=\langle u_2,z_1\rangle=\langle u_1,z_2\rangle=
 \frac{(m-a)x+\sqrt v (y-q)}{\sqrt t},\qquad
 k=\langle w_2,z_1\rangle=\langle w_1,z_2\rangle .
\]
These follow by equating \(\langle Au_2,w_1\rangle=\langle u_2,Aw_1\rangle\) and \(\langle w_2,Aw_1\rangle=\langle w_1,Aw_2\rangle\), respectively. The only additional free scalar Gram entries are \(k\) and \(l=\langle z_1,z_2\rangle\). Let \(c_1=(0,d,0,k)^T,c_2=(d,0,k,0)^T\), \(C=(c_1,c_2)\), and set
\[
 Z=\begin{pmatrix}1&l\\l&1\end{pmatrix}-C^T G^{-1}C,
 \qquad \beta_i=G^{-1}c_i,\qquad M_i=f^T\beta_i.
\]
Conditional on the four initial columns and the indicated equal scalar gates, the two residuals have these deterministic projections on their span. Orthogonal invariance on the complement gives a Haar pair with residual Gram \(Z\). More explicitly the compression after fixing \(Au_1,Au_2\) is independent GOE; after additionally fixing its two by two internal block, its rectangular block is iid Gaussian. Disintegrating its column norms and their product gives precisely this Haar law. In row units the typical mark of tag one is \(M_1+G_1\), and that of tag two in its own gauge is \(s(M_2+G_2)\), where \((G_1,G_2)\sim N(0,Z)\) is independent of \((s,U,V)\). This is an empirical-law limit, by applying the one-tag projection argument to two independent Gaussian columns, followed by their two by two Gram normalization.

[증명] Suppose the two fields have compact support, as for the .758 sextic law. At fixed nonsingular initial Gram, \(M_1\) is bounded. If the typical marginal law of \(K_1\) equals \(N(0,1)\), division of characteristic functions forces \(M_1\sim N(0,1-Z_{11})\). A bounded normal variable is constant, so \(Z_{11}=1\), hence \(d=k=0\). Conversely \(d=k=0\) gives the desired joint marginals for every feasible \(l\). A nonzero \(d\) does not make the joint gate impossible. It shows that a rare direction is necessary. At a fixed row law the corresponding speed-\(n\) debit is strictly positive. Indeed the two different marginal laws are separated by some bounded Lipschitz test. Its empirical value is Lipschitz with constant at most its scalar Lipschitz bound times \(\sqrt{Z_{11}}\) in unit-sphere distance. Alternatively, before Gaussian projection the independent bounded tests satisfy an exponential Chernoff bound. Enlarging by the independent event that the Gaussian radial and removed finite-rank coordinates are within a fixed small tolerance has probability tending to one, just as for one tag. If \(Z_{11}=0\), the empirical law is already fixed by the rows. This argument gives no quantitative global improvement without a comparable debit over all competing row laws.

## Conditional cost of the additional scalars

[증명] Use the parity labels \(s=\pm1\) below independently of the row-spin label. Put
\[
 Q_s=1+s q,\quad \alpha_s=s x/\sqrt{Q_s},\quad R_s=1+s y-\alpha_s^2,
 \quad D_s=s\sqrt v x/Q_s,\quad A_s=\alpha_s^2(m+D_s)+2D_sR_s,
\]
\[
 G_s=\begin{pmatrix}1+s q&s x\\s x&1+s y\end{pmatrix},\quad
 c_s=(s d,s k)^T,\quad T_s=1+s l-c_s^TG_s^{-1}c_s .
\]
For fixed \(q,x,y,k,l\) with \(R_s,T_s>0\), the exact conditional speed-\(n\) cost of the two scalar gates in both replicas and these cross moments, given the four field columns, is
\[
 I(k,l)=\sum_{s=\pm}\left\{\frac{L_s^2}{4}+\frac{S_s-1-\log S_s}{2}\right\},\qquad
 L_s=\frac{a+s(\sqrt v x+a y+\sqrt t k)-A_s}{R_s},\quad S_s=\frac{tT_s}{R_s}.
\]
Here the phrase “given the four field columns” means fixing \(u_1,u_2,w_1,w_2\) and \(Au_i=m u_i+\sqrt v w_i\); the columns \(Aw_i\) remain random. To verify the cost, form \(\widetilde w_s=(w_1+s w_2)/\sqrt2\), project off the two spins, and normalize by \(\sqrt{R_s}\). Call the resulting orthonormal vectors \(p_s\). In the remaining GOE compression the diagonal entry \(p_s^T A p_s\) is \(L_s\), since \(\widetilde w_s^T A\widetilde w_s=A_s+R_s L_s\). Equal Rayleigh gates force the off-diagonal entry to vanish: \(\widetilde w_+^TA\widetilde w_-=(a-a)/2=0\), and all deterministic parity cross terms are zero. Outside the four initial columns, the image of each \(p_s\) is an independent isotropic Gaussian column of variance \(1/n\); its squared norm is \(S_s\). The two squared column lengths cost the displayed chi-square rates. Their scalar product must approach zero by equality of the two physical \(Aw_i\) squared lengths and vanishing internal off-diagonal. Two independent spherical directions have scalar product tending to zero, even after gating both lengths. The off-diagonal scalar GOE target zero likewise costs zero at speed \(n\). These independent variables prove both directions of the rate for shrinking open neighborhoods with dimension limit inside. Equivalently the rectangular Gram has rate \((\operatorname{tr}B-2-\log\det B)/2\) obtained by its two chi-square radii and the spherical dot product. This reasoning requires strict positive parity lengths at the evaluated point.

[증명] The one-tag scalar \(\sigma^2=Z_{11}\) is independent of \(l\). At fixed \(k\), minimizing raw cost over \(l\) fixes \(R_+ S_++R_- S_-=2t\sigma^2\). The unique minimum has \(S_s=1/(1+\lambda R_s)\), where \(\sum_s R_s/(1+\lambda R_s)=2t\sigma^2\) and both denominators are positive. This reduces the raw and one-tag tests to a scalar minimization in \(k\).

## An explicit angular penalty

[증명] Use a finite vector \(F(U)\) of bounded continuous monitors. The target single law forces \(E[F(U)K_1]=0\). Although \(K_1\) is unbounded, its empirical second moment equals one, so its truncated linear tests approximate uniformly in expectation with an error \(\|F\|_\infty/B\) for clipping level \(B\). At fixed pair row law let \(b=E[fF^T],\ H=E[FF^T]-b^T G^{-1}b,\ j=b^TG^{-1}c_1\). The projections of the monitor vectors onto the complement have Gram \(H\); the component of \(z_1\) in this complement is uniform on a sphere of radius \(\sigma\). The limiting conditional cost of just these imposed linear equalities is therefore
\[
 A_F(k)=-\tfrac12\log\left(1-\frac{j^T H^{\dagger}j}{\sigma^2}\right).
\]
The expression presumes \(j\in\operatorname{range}H\) and the fraction below one. Infeasible targets have infinite cost, as does requiring all the residual length in finitely many directions at shrinking tolerance. If \(j=0\), the debit is zero. To see the formula, orthonormalize the positive eigenspace of \(H\). The squared displacement of the required projected sphere coordinate is \(j^T H^{\dagger}j/\sigma^2\); its fixed-dimensional density is proportional to \((1-\|h\|^2)^{(n-O(1))/2}\). Taking local logs yields the claim. For step monitors with finitely many boundary values of zero \(\nu\)-mass, approximate them above and below with continuous tests and control the mark on the intervening strips by Cauchy-Schwarz.

[증명] A joint version stacks monitors \(F(U)\) and \(sF(V)\) as physical feature columns and projects them off the four initial columns, giving feature Gram \(H\). Require the physical tag-one and tag-two diagonal blocks of their products with residual directions to cancel the corresponding fixed projections. If these normalized residual products are the matrix \(B\), their exact joint cost, at positive definite \(Z\), is the infimum over unspecified entries of
\[
 -\tfrac12\log\det(I-Z^{-1/2}B^T H^{\dagger}B Z^{-1/2}).
\]
Retain columns of \(B\) in the range of \(H\), with the determinant matrix positive definite. Rotate an orthonormalized pair along the feature coordinates and their complement. Column two conditional on column one is uniform in its orthogonal complement. Its available squared projection lengths are given by the Schur complement of column one. Multiplication of the preceding single-sphere densities gives the determinant, up to terms with zero exponential rate. Including further bounded joint-mark monitors can charge additional cost.

[수치만] On the 512-bin primal at \(q=.97\), the signed inputs are \(x=.0504159831983\), \(y=.8614197602110\), hence \(d=.0026466688804\). The exact raw conditional cost is minimized numerically at \(k=.0560522606\), \(l=.8774050116\), and equals .00329120596362714. The separate canonical two-multiplier minimization gives .00329120596362720. Reoptimizing \(k,l\) with one tag's four linear monitors, the 512-bin monitor and \(U^2,U^3,U^4\), costs an additional .00007928738 on this fixed row law. This debit is smaller than the ungated witness excess .0001249615. The paired monitor has a larger directed debit for the independently fixed parity realization. These figures leave open whether the full empirical product gate rejects all positive excess. [Raw primal and Haar cap](haar_gate.py) · [Output](haar.log) · [Paired monitor](../e758-frame/certify.log)

~~~sh
python3 -B haar_gate.py
~~~

## Entropy optimization for both continuous marginals at one field-pair law

[증명] Write \(r=(s,U,V)\), with prescribed compact row law \(P\). Let \(Y=(K_1,sK_2)\) use the same physical gauge for both columns. Set \(Z_0=((1,l),(l,1))\) in row notation, assume \(Z\succ0\), and consider conditional laws \(Q_r(dY)\) with
\[
 E[fY^T]=C,\qquad E[YY^T]=Z_0,\qquad
 (U,Y_1)\sim P_U\otimes\phi,\quad (V,sY_2)\sim P_V\otimes\phi,
\]
where \(\phi\) is the standard Gaussian law. At these fixed macroscopic coordinates any such kernel has the exact identity
\[
 E_P D\big(Q_r\|N(C^TG^{-1}f,Z)\big)
 =E_P D\big(Q_r\|N(0,Z_0)\big)
       +\tfrac12\log(\det Z/\det Z_0).
\]
The quadratic terms in the Gaussian log densities have the same mean, namely two, since the given cross moments give \(E[(Y-C^TG^{-1}f)(Y-C^TG^{-1}f)^T]=Z\). This writes the direction-only optimization as a Gaussian marginal entropy problem with three fixed cross moments \(d,k,l\), once the initial field pair is given.

[증명] The infimum of either side gives the shrinking-neighborhood conditional angular rate at this fixed law. The comparison allows limits through open neighborhoods of all field, Gram, and mark constraints, with \(n\to\infty\) inside. Here are details of both directions. Generate two independent Gaussian columns in \(\mathbb R^n\), remove their projections onto the physical four-column span, and right-normalize their Gram to the identity. Their resulting directions are independent of the removed projections and the complementary two by two Gaussian Gram. Multiplying by \(Z^{1/2}\) and adding the projected means gives the requisite mark columns. In the inverse coupling, adding back the removed projections and restoring the Gaussian radial Gram yields independent rows with reference laws \(N(C^TG^{-1}f,Z)\). Imposing tolerances on removed coefficients and radial Gram costs probability tending to one, independently of the Haar directions, and changes empirical vectors by arbitrarily small root mean square. Thus the exponential upper for the Haar probability follows from the independent row entropy bound and the moment gates. For this upper, weak convergence to the target Gaussian marginals plus the prescribed unit second moments leaves no escaped second moment: for each marginal subtract \(E\min(K^2,B^2)\) from one and then send \(B\) to infinity. This also controls cross moments by Cauchy-Schwarz. Exponential tightness of the weak empirical law follows from Gaussian tail tightness and bounded row data. The independent-row upper for bounded continuous test potentials follows from exponential Markov; finite partitions and the variational identity for relative entropy give the displayed infimum. Continuous potentials suffice on the compact row domain and tight mark marginals, by approximation of finite partitions with null boundaries.

[증명] Conversely, for a finite-entropy kernel satisfying the constraints, group the continuous field rows into finitely many small-diameter cells with \(P\)-null boundaries and mix the kernel over each cell. Generate rows independently from their cell laws. These triangular arrays satisfy the empirical mark, cross-moment, and radial Gram constraints within an error tending to zero as the cell diameter shrinks. For fixed partition this follows by the weak law for iid samples in each non-null cell; the kernels have finite second moments. Rows in cells of zero asymptotic mass may use the reference kernel. The mean and Gaussian normalizer of the reference depend uniformly continuously on compact \(f\); their log-density differences are bounded by a constant times the cell diameter times \(1+|Y|\). Jensen's inequality for mixing bounds the entropy per row above by the indicated kernel cost plus an error tending to zero. The entropy inequality against the product Gaussian reference thus gives local probability at least \(\exp[-n(E_P D+o(1))]\) in the successive limits. On this event, empirical radial Gram and projections satisfy the required tolerance. Forward projection and Gram normalization change the rows by a vanishing root mean square, since \(G,Z\) are positive definite and the margins are fixed. This maps the event into a relaxed Haar event. This conditional result alone gives no quenched count.

[증명] For one tag only, let \(B=(s,sV)\). The mark target has zero mean and unit variance conditional on \(U\). All additional cross constraints reduce to \(E[B K]=(d,k)\). The optimal single-tag debit has the simpler form
\[
 \tfrac12\log\sigma^2+\inf I(K;B\mid U),\qquad
 K\mid U\sim N(0,1),\quad (U,B)\text{ prescribed},\quad E[BK]=(d,k).
\]
The coordinate \(B\) determines \((s,V)\). This identity follows by disintegrating the entropy relative to a standard Gaussian independent of the row, then applying the preceding quadratic cancellation in dimension one. These formulas permit primal tests of an upper on the angular debit as well as dual tests of a lower. An upper on the debit below the tabulated excess would give a surviving pair witness only after combining it with the *same* row law and *same* choices of \(k,l\).
