# Hard single-spin replica action and the transition

[물리] The observable counts configurations with signed fields \(H_i=\sigma_i(J\sigma)_i>0\) and \(N^{-1}\sum H_i=2e\). The historical energy is \(-e\). The derivation starts directly from this observable. Continuation in replica number and the choice of saddle are physical assumptions. The expansion below is derived here. For reproducibility see landau.py and rs_curve.py in this directory.

## Disorder average and critical mode

[물리] Introduce \(n\) copies. In copy \(a\), a Fourier variable \(z_a\) on the imaginary axis imposes \(h_a=S_a(JS_a)_i\) with site term \(-z_a h_a\), \(h_a\ge0\). A multiplier \(\theta\) couples to \(h_a\). Put \(X_a=(S_a,S_a z_a)^T\) and \(K=\left(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right)\). The Gaussian bond average contributes
\[
 \frac1{2N}\sum_{i<j}\Big(\sum_aX_{ia}^TKX_{ja}\Big)^2
 =\frac N4\sum_{ab}\operatorname{tr}(M_{ab}^TKM_{ab}K)+O(1),
 \qquad M_{ab}=N^{-1}\sum_i X_{ia}X_{ib}^T .
\]
The omitted diagonal-site term is subextensive at the bounded-moment saddle. Its formal conjugate satisfies \(B_{ab}=KM_{ab}K\). In the site exponential, each unordered off-diagonal pair contributes \(X_a^TB_{ab}X_b\), and the diagonal contributes \(X_a^TB_{aa}X_a/2\). The cost for each unordered off-diagonal pair is \(\operatorname{tr}(B_{ab}^TKB_{ab}K)/2\). Site averages involving imaginary-axis variables can have signed second moments.

[물리] Write \(v=\operatorname{Var}H\) for the annealed field \(H\) with density proportional to \(\exp[-(h-u)^2/2]1_{h>0}\) and \(2e=u+\phi(u)/\Phi(u)\). At the product saddle with \(t=\langle z\rangle\), integrating the Fourier variable leaves the site weight \(\exp[-(h-t)^2/2+\theta h]\). Inserting \(z\) or \(z^2\) gives \(h-t\) or \((h-t)^2-1\). Hence \(t=2e-t=e,\ \theta=u-e\), and
\[
 C=\langle X X^T\rangle=
 \begin{pmatrix}1&e\\e&v+e^2-1\end{pmatrix}.
\]
With \(\rho=v+e^2-1>0\) near the transition, \(KC\) has eigenvalues \(e\pm\sqrt\rho\). The positive one \(\lambda=e+\sqrt\rho\) equals one exactly at \(D=v-(2-2e)=0\). This reproduces the truncated-field marginality test in De Chirico and Leuzzi (C21), there attributed to Bray and Moore (A5.16). The other eigenvalue at this point is \(2e_c-1\simeq0.3443\), so the transverse products of eigenvalues stay away from one. The diagonal and energy variables have annealed action \(-t^2/2-2e\theta+\theta t+\theta^2/2+\log[2\Phi(t+\theta)]\). Its Hessian in \((t,\theta)\) has entries \(v-2,v,v\) and determinant \(-2v\). [De Chirico and Leuzzi, Appendix C](https://arxiv.org/pdf/2609.04006v2)

## Cubic expansion

[물리] Choose \(l=(\sqrt\rho,1)^T/\sqrt{2\sqrt\rho\,\lambda}\). Then \(KCl=\lambda l,\ l^TCl=1,\ l^TKl=1/\lambda\). Set \(Y=l^TX\), \(B_{ab}=\alpha_{ab}ll^T\). The independent sign symmetry of each replica gives \(\langle Y\rangle=\langle Y^3\rangle=0\). For each positive integer \(n\), the connected expansion of \(\sum_{a<b}\alpha_{ab}Y_aY_b\) gives
\[
 \mathcal F_n-n\Sigma_{\rm ann}
 =\frac A2\sum_{a<b}\alpha_{ab}^2+
 \sum_{a<b<c}\alpha_{ab}\alpha_{bc}\alpha_{ca}
 +O(\|\alpha\|^4),\qquad A=1-\lambda^{-2}.
\]
The quadratic site term uses \(\langle Y^2\rangle=1\). For a triangle, each of the six orderings gives the same product of second moments. A repeated-edge cubic vanishes. The noncritical diagonal and transverse components have zero linear forcing along this soft eigenvector. Their stationary shifts begin at order \(\alpha^2\) and change the action at order \(\alpha^4\).

[물리] Under ordinary RS set every \(\alpha_{ab}=\alpha\). The continued action divided by \(n\) at \(n=0\) is \(-A\alpha^2/4+\alpha^3/3\). Hence \(\alpha=A/2+O(A^2)\) and the loss is \(A^3/48+O(A^4)\). Under the one-step ansatz with zero between-block overlaps, the analytic numbers of pairs and triangles per replica are \((x-1)/2\) and \((x-1)(x-2)/6\), where \(x=m_1\). Thus
\[
 \alpha=\frac A{2-x}+O(A^2),\qquad
 \Sigma_{\rm ann}-\mathcal F_{1{\rm RSB}}
 =\frac{(1-x)A^3}{12(2-x)^2}+O(A^4).
\]
The \(x\)-derivative of the cubic coefficient is \(-x/[12(2-x)^3]\). A regular stationary branch continuing through the bifurcation with \(0<x<1\) therefore has \(x=O(A)\). The polynomial coefficients for a connected edge graph in a block have a factor \(x-1\), so the nonzero-branch amplitude equation after dividing by \(x-1\) is regular even as \(x\uparrow1\). The derivative excludes this latter limit for the continuing stationary branch. The exactly collapsed parametrization at \(x=1\) yields annealed.

[물리] The identity \(\lambda-1=D/[\sqrt{(1-e)^2+D}+1-e]\), together with \(v_c=2(1-e_c)\), now gives for both continuing saddles
\[
 \Sigma_{\rm ann}-\Sigma_{\rm phys}
 =\frac{D'(e_c)^3}{6v_c^3}(e-e_c)^3+O((e-e_c)^4).
\]
The product continuation has zero deficit at every order. Its Hessian loses stability at \(D=0\). The interacting saddle is the one predicting the cubic loss.

## Exact identity of the formal one-block actions

[물리] Write \(\Delta=1-q\), \(g=(g_1,g_2)\sim N(0,\left(\begin{smallmatrix}w&a\\a&q\end{smallmatrix}\right))\), and \(d_S=t-a+Sg_2\). Completing the Gaussian square for the common fields within one block, subtracting its diagonal, and integrating \(h>0\) gives
\[
 I(g)=\sum_{S=\pm1}\exp(Sg_1+\theta d_S+\tfrac12\Delta\theta^2)
       \Phi((d_S+\Delta\theta)/\sqrt\Delta),\qquad
 F_x=-2e\theta-\tfrac12(t^2+w)+\tfrac{1-x}{2}(a^2+qw)+x^{-1}\log\mathbb E I^x .
\]
The last term at \(x=0\) is \(\mathbb E\log I\). The unused diagonal conjugate cancels since \(S^2=1\).

[물리] In the notation of De Chirico and Leuzzi put \(\theta=y/2,\ q=l_{Q_1},\ t=k_A+\theta,\ a=k_{A_1}+\theta q,\ w=w_{C_1}+2\theta k_{A_1}+\theta^2q\). Define \(g_2=w_1,\ g_1=\tilde v_1+\theta w_1\). Their covariance (F2) then becomes the matrix above. Their two-half-line mass in PDF Eq. (H10), HTML Eq. (135), obeys
\[
 \log I-\log\zeta_h^0=-\theta(k_A-k_{A_1})-\tfrac12\Delta\theta^2-(k_A-k_{A_1})^2/(2\Delta).
\]
Substitution into \(F_x\) gives exactly \(-ye-y\Phi^{1{\rm RSB},0}_{2G}(y)\) from PDF (F3), HTML (108), before solving the stationary equations. This verifies the physical action comparison. It supplies no bijection between random marginal TAP states and discrete local minima. [De Chirico and Leuzzi, Appendices F and H](https://arxiv.org/pdf/2609.04006v2)

[물리] De Chirico and Leuzzi's zero-field RS choice is \(Q_0=A_0=C_0=0\). After Appendix D, Eq. (D5) (HTML Eq. (76)), they continue with the annealed exponent for this choice and obtain their correlated curve by optimizing a positive 1RSB breakpoint. The positive-overlap \(x=0\) solution tabulated here is our stationary continuation of the limiting zero-temperature hard-spin equations. Its existence by itself does not connect it to the authors' finite-temperature RS saddle. In Bray and Moore's 1981 J. Phys. A letter, p. L380, the authors identify replica-label-independent off-diagonal parameters with the scheme used by Roberts and describe its stability as doubtful below the correlation threshold. Their series there is near \(T_c\). [De Chirico and Leuzzi, Appendix D](https://arxiv.org/html/2609.04006v2#A4) · [Bray and Moore, J. Phys. A 14, L380](https://doi.org/10.1088/0305-4470/14/9/012)

## Numerical checks and attribution

[수치만] Two 75-digit computations agree on \(e_c=0.67213297588087786486107979202151978\) and \(D'(e_c)^3/(6v_c^3)=14.406097032874389756018635366660063\). One differentiates the soft eigenvalue using an inverse Mills ratio. The other integrates the half-line density directly, using its third centered moment \(\mu_3\) and \(D'=2+2\mu_3/v_c\). The code checks 63 decimal places. Exact symbolic checks verify the block stationary polynomial and both actions' constant terms, and the sign-spin trace at integer \(2\le n\le8\) tests the triangle multiplicities. A halved triangle contribution fails at \(n=4\). See landau.py and landau.log.

[수치만] The RS solver fixes \(x=0\), with \(M=\langle S\rangle_g,\ N=\langle Sz\rangle_g\), and solves \(q=\mathbb EM^2,\ a=\mathbb EMN,\ w=\mathbb EN^2,\ t=\mathbb E\langle z\rangle_g\). Gaussian integration by parts and \(2e=\mathbb E\langle h\rangle_g\) give \(t=e+aq\). The solver eliminates \(t\), checks the independent mean-energy residual, and compares normal quadrature at orders 112, 184 and 256. The table rs-curve.csv contains the physical branch, all parameters and the difference of the two higher orders. These finite-depth calculations have no directed integration error in this script.

[물리] Roberts (1981, pp. 3015 to 3025) studies zero-temperature SK metastable states under ordinary RS. We checked his institutional and publisher abstracts. The publisher's PDF route returned an access page, so no formula or coefficient above is assigned a Roberts equation number. Bray and Moore's large-coordination study specifies the single-spin flip test. The reference to their companion internal-field paper's (A5.16) was verified in De Chirico and Leuzzi's (C21). [Roberts](https://doi.org/10.1088/0022-3719/14/21/018) · [Roberts, institutional record](https://research.manchester.ac.uk/en/publications/metastable-states-and-innocent-replica-theory-in-an-ising-spin-gl/) · [Bray and Moore, short-range calculation](https://doi.org/10.1088/0022-3719/14/9/016) · [Bray and Moore, internal fields](https://doi.org/10.1088/0022-3719/14/19/013)

[물리] Crisanti, Leuzzi, Parisi and Rizzo impose BRST symmetry in a modified full-RSB TAP calculation. They find instability away from equilibrium. This supplies no admissible positive-complexity hard-spin curve with a bifurcation coefficient at \(e_c\). BRST is a symmetry of the TAP stationary-point calculation. RS refers to permutations of replicas. Kent-Dobias Sec. 3.5, (168) to (169) and Fig. 6, computes total and marginal TAP annealed complexities. Sec. 4, (170) to (171), describes the quenched extension and Appendix B treats spherical models. These sections supply no quenched hard-Ising coefficient. [Crisanti et al., abstract and stability analysis](https://arxiv.org/pdf/cond-mat/0309256) · [Kent-Dobias, Sec. 3.5](https://arxiv.org/html/2606.28298v1#S3.SS5) · [Kent-Dobias, Sec. 4](https://arxiv.org/html/2606.28298v1#S4)

## Splitting of the two physical approximations

[물리] The replicated hard-spin graph expansion gives an independent check of the degree at which the two correlated predictions separate. Put \(M=\langle Y^4\rangle\) at criticality. At fourth degree the connected graph enumeration per replica for one block gives \(Q(x)\alpha^4\), where
\[
 Q(x)=\frac{(x-1)(M^2-3)}{48}
     +\frac{(x-1)(x-2)(M-1)}8
     +\frac{(x-1)(x-2)(x-3)}8.
\]
The contributing graphs are a single edge repeated four times, two neighboring doubled edges, and one four-vertex cycle. Sign symmetry excludes every graph containing an odd-degree vertex. In coordinates diagonalizing \(KC\), the two soft legs into a triangle have zero contraction with a transverse leg. Therefore no transverse off-diagonal field is forced at order \(\alpha^2\). Eliminating the scalar and energy variables adds a multiple of \((x-1)^2\alpha^4\). After putting \(\alpha=A/(2-x)\) this term has zero derivative in \(x\) at zero. Corrections to the stationary amplitude do not contribute at order \(A^4\).

[물리] For the remaining term one obtains \(\partial_x[Q(x)/(2-x)^4]_{x=0}=-(M-3)^2/768\). The cubic action at the saddle has \(x\)-curvature \(A^3/96\) at zero. The optimized \(x\) and the difference in stationary complexities consequently satisfy
\[
 x_*\sim(M-3)^2 A/8,\qquad F_{0}-F_{x_*}\sim (M-3)^4 A^5/12288 .
\]
These derivatives compare the actions at fixed physical energy. At the threshold the Fourier moments of \(z\) are those of \(H-e_c+iG\) for independent \(G\sim N(0,1)\) inside the site integral. The sign multiplying \(Y\) is independent. Therefore
\[
 M-3=\kappa_c/v_c^2,\qquad
 \kappa_c=\mathbb E(1+H-2e_c)^4-3(1+v_c)^2 .
\]
The test graph_four.py enumerates the exact fourth cumulant over \(4^n\) assignments for \(2\le n\le7\), using a nonconstant single-site magnitude, and rejects a halved cycle coefficient. It evaluates \(F_0-F_{x_*}\sim64.3869114004538631579950\,\delta^5\) and \(x_*/q\to0.62707212647033590330116\), with \(q\simeq A/(2v_c)\). The separate Gaussian-site calculation and the two-stationary-point computation give the same normalization. [Separate computation and numerical continuation](../replica-action/SPLITTING.md)
