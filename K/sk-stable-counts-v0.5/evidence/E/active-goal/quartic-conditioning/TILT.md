# A full one-state joint law with Gaussian coordinates in a narrow band

[증명] Consider a bounded positive regular directional law at fixed depth, with prescribed mean \(m=2e\), variance \(v>0\), an upper band \(B_0\) of directional mass \(p\), and directional band mean \(m_B\) and variance \(s_B^2>0\). In the near-critical limit assume \(v\to v_c\), \(m_B\to2\), \(s_B\to0\), and let the positive allowed input margin of the row tend to zero. The following local entropy construction is uniform under these limits, including arbitrarily rapid decay of \(s_B\). The conclusion gives one-state rates, moment estimates and a pair obstruction for a fixed bounded scalar tilt. The global pair inequality for arbitrary signed spectral data has separate assumptions.

## Coordinates, probability law and sharp single-state cost

[증명] Take unit spin \(u\), centered normalized field \(w=(Au-mu)/\sqrt v\), and the two orthonormal marks
\[
 z_1=\Pi_{B_0}u/\sqrt p,\qquad z_2=(A-m_B)\Pi_{B_0}u/(\sqrt p\,s_B).
\]
The second mark absorbs all band contributions of both \(u,Au\). At fixed positive bandwidth its normalization is finite. Use the actual finite-spectrum band moments, then send their tolerances to zero at fixed depth and bandwidth before the depth limit. The Gram of the spin and row is \(I_2\), that of the band marks is \(I_2\), and their mixed Gram (bulk mark rows and band mark columns) is exactly
\[
 L=\sqrt p\begin{pmatrix}1&0\\(m_B-m)/\sqrt v&s_B/\sqrt v\end{pmatrix}.
\]
Consequently the two vectors obtained by taking \((I-\Pi_{B_0})(u,w)\) and normalizing with their self Gram correspond at each site to \(C=(I-LL^{\mathsf T})^{-1/2}(A_0-L B)\) in the probabilistic notation below. This is a spectral orthogonal split, so the complementary vectors have zero Gram with either band's two marks for every spin pair taken on the same band, even across copies.

[증명] Let \(X=(H-m)/\sqrt v\) with \(H\) a Gaussian linear/quadratic tilt on the required half-line adjusted to mean \(m\), variance \(v\). Let \(S\) be an independent fair sign, set \(A_0=(S,SX)^\mathsf T\). In the tagged Gaussian representation use the reference
\[
 P: \quad B=L^{\mathsf T}A_0+(I-L^{\mathsf T}L)^{1/2}G,\qquad G\sim N(0,I_2)\ \text{ independent}.
\]
Haar residual-frame binning gives this two-vector Gaussian representation up to the exact Gram and row shells, as in [the one-band derivation](../joint-coordinate/PROOF.md). The row has one scalar normalization with positive scale. Conditional on the row, the independent Gaussian columns for the two band coordinates are projected off the two mark columns and normalized with their two-by-two Gram. For a one-state tilted law with the same mean, covariance and cross Gram these shells are typical. The original spin count can use balanced spins at exponential rate \(\log2\), with asymptotic half proportions for odd sizes. Equivalently sum over the signs in the one-row entropy.

[증명] Denote standard Gaussian measure on the plane by \(\phi_2\) and \(r=dP_B/d\phi_2\). Define \(Q_0=dP/r(B)\). The corrected law \(Q\) keeps \(B\sim\phi_2\) and tilts \(Q_0(dS,dX\mid B)\) by
\[
 \frac{\exp(\eta_1 X+\eta_2X^2+A_0^{\mathsf T}K B)}
 {E_P[\exp(\eta_1 X+\eta_2X^2+A_0^{\mathsf T}K B)\mid B]}.
\]
There are two scalars and four entries of \(K\); choose them to give \(EX=0,\ EX^2=1,\ E[A_0B^{\mathsf T}]=L\). The transformation \((S,X,B)\to(-S,X,-B)\) preserves both reference and tilted laws. In particular \(EA_0=0\) and the two signs remain equally frequent. The refit attains every single-state Gram, so \(EC=0,\ ECC^{\mathsf T}=I_2,\ ECB^{\mathsf T}=0\).

[증명] Here is the leading cost of forcing the Gaussian band marginal. The potentially discrete signal \(A_0\) has mean zero, covariance identity, global sign symmetry and \(E\exp(c|A_0|^2)\le C\) uniformly near criticality. To expand the output density in Gaussian Hermites, smooth \(A_0\) first at a small fixed correlation \(h>0\), forming \(V=hA_0+\sqrt{1-h^2}\,G_0\). Its density relative to \(\phi_2\) is uniformly bounded in \(L^2\): use Jensen's inequality on the Gaussian mixture and complete the square in the squared density ratio of each component, leaving at most \(C\exp(C h^2|A_0|^2)\). Now \(B\) is obtained in law by Gaussian smoothing of \(V\) with correlation operator \(L^{\mathsf T}/h\). Diagonalizing this operator by orthogonal singular-vector matrices gives contraction on degree \(j\) at most \((\|L\|/h)^j\). Degree two vanishes by covariance matching, odd degrees by the global sign. Its degree-four coefficient is given exactly by contracting the fourth cumulant of \(A_0\) with \(L\) in all four slots. As \(p\downarrow0\), the second column of \(L/\sqrt p\) tends to zero, whereas the projection on the initial column tends to \(S(1+H_c-m_c)\), with \(H_c\) the critical truncated row. Thus
\[
 r-1=\frac{p^2\kappa_{4,c}}{24}H_4(B_1)+o_{L^2(\phi_2)}(p^2),\qquad
 \kappa_{4,c}=E(1+H_c-m_c)^4-3(1+v_c)^2 .
\]
All degrees six and higher contribute \(O_{L^2}(p^3)\). The same expansion holds in any fixed finite \(L^k\) by Gaussian hypercontractivity, using the smoothing operator times \(\sqrt{k-1}\) for the \(L^2\) bound. Jensen's inequality on the Gaussian mixture yields \(r(b)\ge c_1\exp[-C p(1+|b|^2)]\) for \(p\) sufficiently small. Expanding \(-\log r\) under \(\phi_2\), its integrated third-order remainder is \(O(p^6)\) by the \(L^6\) and inverse-density bounds. This proves
\[
 D(Q_0\Vert P)=D(\phi_2\Vert P_B)=\kappa_{4,c}^2p^4/48+o(p^4).
\]
Positivity and a numerical enclosure of \(\kappa_{4,c}^2/48\) follow from the [critical moment calculation](IDENTITY.md).

[증명] To quantify the six refitting parameters, let \(f=(X,X^2,A_0\otimes B)\), \(t=(0,1,\operatorname{vec}L)\). The conditional mean of \(X\) or \(X^2\) under the reference equals a constant plus \(O_{L^k(\phi_2)}(p)\), and that of \(A_0\) is \(O_{L^k}(\sqrt p)\); the pointwise estimates below apply with all refit parameters zero. Multiplication by any fixed polynomial in \(B\) preserves these orders. Since \(E_{\phi_2}(r-1)=0\),
\[
 t-E_{Q_0}f=E_{\phi_2}[(r-1) E_P(f\mid B)]=O(p^{5/2}).
\]
The Hessian of the averaged conditional log normalizer at \(L=0,\eta=K=0\) is block diagonal: \(\operatorname{Cov}(X,X^2)>0\) in two dimensions and the four-by-four identity from \(A_0\otimes B\). The blocks have zero cross covariance by the independent fair sign. The integrals have continuous derivatives through order three in a fixed parameter neighborhood, uniformly in the row shape near criticality. Indeed conditionally on \(B\) and each sign, \(X\) is a truncated scalar Gaussian with bounded positive precision and affine location in \(B\); its normalized fixed-degree moments grow at most polynomially in \(B\). Integrate those derivative bounds against the fixed Gaussian marginal. Uniform invertibility and the implicit function theorem give parameters of size \(O(p^{5/2})\). By the conditional entropy identity,
\[
 D(Q\Vert P)=D(Q_0\Vert P)+O(p^5)=\kappa_{4,c}^2p^4/48+o(p^4).
\]
The same tilt minimizes auxiliary entropy among laws with these six moments and Gaussian \(B\), by the relative-entropy identity against \(Q\). This conclusion concerns the auxiliary one-site constraints.

[증명] For sufficiently small positive field margin, the matching scalar row precision exists since the positive-row two-moment Hessian is nonsingular. It tends to the zero-margin precision as the margin tends to zero at each fixed \(e\). The estimates are uniform on a critical neighborhood of such row parameters. Taking slightly stronger input margins for the one-state lower, one may change measure to \(Q\) independently across the sign blocks; its empirical moments, weak joint law and per-site log likelihood converge by the law of large numbers and finite entropy. Returning the Gaussian row to the normalized spherical row replaces all aligned fields by a common increasing affine map arbitrarily close to the identity; the lower edge of the half-line therefore moves by an arbitrarily small amount. The remaining two-column projection and Gram normalization produce vanishing RMS errors in the band marks, preserving weak gates and matched averages of quadratic functions. Their Gaussian projection/norm shells are independent of the normalized frame before changing density. This gives the lower on the tagged exponent with the prescribed joint law. The upper follows from the dual tests and shells exactly as in the [conditional entropy proof](../joint-coordinate/PROOF.md). Thus the one-state exponent on these gates is the regular spectral and matched-row single rate minus the displayed entropy loss, using vanishing tolerances and the starting margin limit. No pair statement is required for this annealed assertion.

## Conditional Hermite moments needed by a pair estimate

[증명] Write \(B=b\), and \(h_0=(1,X)^\mathsf T\). In the exact law above, conditionally on \(b\), the sign and row have density proportional to \(\exp[S h_0^{\mathsf T}D b]\) relative to a fair sign and a scalar base law \(\mu'\). Here
\[
 D=L(I-L^{\mathsf T}L)^{-1}+K,\quad
 d\mu'\propto d\mu_X\exp\left[\eta_1 X+\eta_2X^2-
 \tfrac12 h_0^{\mathsf T}L(I-L^{\mathsf T}L)^{-1}L^{\mathsf T}h_0\right].
\]
We have \(\|D\|=O(\sqrt p)\), \(\mu'\) has uniform Gaussian-square moments, and the conditional normalizer is \(E_{\mu'}\cosh(h_0^{\mathsf T}D b)\ge1\). For a fixed-degree polynomial \(g(X)\), the conditional unsigned expectation equals \(E_{\mu'}g+O_{g,k}(p)\) in \(L^k(\phi_2)\). The signed expectation is \(E_{\mu'}[g h_0^{\mathsf T}]D b+O_{g,k}(p^{3/2})\). These remainder estimates also hold after multiplication by any fixed polynomial in \(b\). Indeed use \(|\cosh x-1|\le x^2e^{|x|}\), \(|\sinh x-x|\le |x|^3e^{|x|}\), and divide by the conditional normalizer; the product of the normalizer error with the leading linear term has cubic order. The majorants are powers of \(|D b|\) times \(C_g\exp(C_g|D b|^2)\), by the scalar Gaussian-square bound. All fixed \(k\) are allowed by taking \(p\) sufficiently small.

[증명] Let \(F_{\alpha}(b)=E_Q[H_\alpha(C)\mid B=b]\) with product probabilists' Hermites \(H_\alpha\) in two bulk coordinates. For total degrees \(j=1,2,3\),
\[
 \begin{array}{c|c|c}
 j&\text{minimum total Hermite degree of }F_\alpha\text{ under }\phi_2
 &\|F_\alpha\|_{L^k(\phi_2)}\\ \hline
 1&3&O_k(p^{3/2})\\
 2&2&O_k(p)\\
 3&1&O_k(\sqrt p).
 \end{array}
\]
For \(j=1\), the preceding odd expectation is affine-linear with cubic-order remainder. The true mixed Gram ensures \(E[A_0 B^{\mathsf T}]=L\). Hence subtracting \(Lb\) cancels its entire degree-one projection. The difference between the preceding Taylor linear term and the Hermite linear projection is also \(O(p^{3/2})\), by taking the Gaussian inner products of its error with the two linear coordinates. The inverse square root of the bulk Gram is uniformly bounded. Oddness leaves Hermite rank at least three. For \(j=2\) the unsigned conditional quadratic moment has a constant leading part, and mixed terms with \(Lb\) are \(O(p)\). Subtracting the unconditional covariance cancels the constant projection exactly; parity then gives rank two. For \(j=3\) the conditional cubic of \(A_0\) is odd of order \(O(\sqrt p)\), and all terms containing \(Lb\) have that order or smaller. This includes the linear contractions subtracted by the degree-three Hermites. Oddness gives the stated rank. Polynomially weighted versions of the norm estimates hold as above.

[증명] The entire corrected joint law has a uniform square exponential moment of \(C\). Under its conditional density, bound the numerator for \(e^{c|X|^2}\) by \(E_{\mu'}e^{c|X|^2+|h_0^{\mathsf T}Db|}\le C e^{C\|D\|^2 |b|^2}\) at fixed sufficiently small \(c>0\). Divide by a normalizer at least one and integrate over Gaussian \(b\), keeping a small Gaussian-square moment of \(b\) for the bulk subtraction if needed. Thus \(E e^{c'|C|^2}\le C'\) uniformly. In particular for every fixed \(k\ge2\) and every multi-index,
\[
 \|F_{\alpha}\|_k\le C_k^{|\alpha|}\sqrt{\alpha!}.
\]
Apply conditional Jensen to reduce to \(H_\alpha(C)\), then the complex Gaussian generating function. Its \(L^k\) norm on a polydisc of radii \(r_i\) is bounded by \(C e^{C_k\sum r_i^2}\) using the square exponential moment. Cauchy's coefficient formula gives \(\alpha! C e^{C_k\sum r_i^2}\prod r_i^{-\alpha_i}\). Take \(r_i\) proportional to \(\sqrt{\alpha_i}\) in the nonzero degrees, set unused variables to zero, and use Stirling's inequalities. The degree-zero case is exact.

## A fixed bounded scalar correction on the pure-sharing branch

[증명] In the simpler single-band-mark model let \(\psi\) be a fixed, even bounded smooth test of mean zero, orthogonal to \(H_2\) in Gaussian measure. Write \(\psi=\sum_{j\ge4} c_j H_j\). Apply the per-state tilt \(\exp(\lambda p^2\sum_i\psi(z_i\sqrt n))\), to the one-body and to both copies of the raw pure-sharing row chart \(q=\theta p\). Its leading iid variational log-mgf effect, added to the raw pair excess, divided by \(p^4\), is
\[
 24\theta^4(\kappa_{4,c}/24+\lambda c_4)^2+
 \lambda^2\sum_{j\ge6}j!c_j^2\theta^j .
\]
Indeed the two-copy mean minus twice the one-copy mean is \(2p^2\kappa_{4,c}\theta^4\langle\psi,H_4\rangle/24+o(p^2)\) by the [two-column Hermite expansion](PAIR.md); the cross covariance tends to \(\sum j!c_j^2\theta^j\) under the bivariate Gaussian. Orthogonality to Hermites of degrees at most two makes projections on the fixed Gram/mean-score constraints vanish at \(p=0\) in the interior pair chart at each fixed \(|\theta|<1\). This leaves the same leading normalized cumulant correction when those finite moments are fixed: minimize the log mgf in the moment multipliers locally, using the positive Hessian in independent constraint coordinates. Since the test is bounded and the row tilts have a uniform exponential-square moment, the small-parameter expansion is valid at each fixed interior \(\theta\). For any nonzero fixed interior \(\theta\) a fixed bounded surrogate with \(c_4\ne0\) leaves a strictly positive leading coefficient for every constant \(\lambda\), since a pure nonconstant fourth Hermite is unbounded. Shrinking a spectral band at a fixed scalar tilt would still have to compensate that cost. The full Gaussian marginal construction above adapts its tilt through all test functions and the Gram refit.
