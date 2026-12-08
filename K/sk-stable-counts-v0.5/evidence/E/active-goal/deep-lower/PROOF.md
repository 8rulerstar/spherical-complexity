# A quartic field law with a Rayleigh gate at energy .755

[구간산술 인증] At \(e=.755\) the gated single-state rate lies in \((.00148055,.00148056)\). At zero overlap the independent pair is the unique global maximizer of the variational exponent. The curvature coefficient after maximizing locally over the pair empirical laws belongs to \((-.007644,-.007643)\). A directed covering also proves the strict global pair bound for every feasible row law throughout \(.04\le |q|\le .98\), uniformly along the translates \(e\in[.7528,.755]\). [Global certificate](MIDDLE.md)

## Count and normalizations

[증명] Put \(m=2e,\ b=.055,\ L=8.5,\ T=(x-m)/.7\) and \(a=-.139\). On \([b,L]\) take the law \(\mu\) proportional to
\[
 (2\pi)^{-1/2}\exp[-(x-e)^2/2+lT-.131386205766T^2+.076T^3-.0142T^4]\,dx .
\]
Choose \(l\) so that \(E_\mu T=0\); the derivative of this mean is the positive variance. Denote the four tilt coefficients by \(\eta\), the normalizer by \(Z\), \(v=\operatorname{Var}_\mu X\) and \(F_4=E_\mu(X-m)^4/v^2\). Gate the four empirical moments in narrow neighborhoods of their expectations and the signed fields in \([b,L]\). For the normalized spin \(u\) in full GOE, use \(w=(Au-m_u u)/\sqrt{v_u}\), where \(m_u=\langle u,Au\rangle\), \(v_u=\|Au-m_u u\|^2\). Also gate \(w^TAw\) near \(a\). Given \(Au\), this is an independent \(N(0,2/n)\). Exponential tilting of the one-spin fields gives the single-state rate
\[
 J=\log2-e^2/2+\log Z-\sum_{k=1}^4\eta_k E_\mu T^k-a^2/4.
\]
One can take all windows after fixing the law, then narrow them after the large-size limit. The compact field interval makes the moment tests bounded. [Field tilt and GOE amplification](../rayleigh/PROOF.md)

[구간산술 인증] Two Arb Gauss rules enclose the signs of the mean equation at .26290415929040 and .26290415929046. On each integration bin the Gaussian error formula uses Cauchy's derivative inequality on radius .35, an outward complex polynomial enclosure there, and the exact Gauss remainder. The resulting \(v\) belongs to \((.5369999999997,.5370000000000)\) and \(F_4\) to \((3.01271,3.01273)\). [Directed verifier](single.py) · [Output](single.log)

## Pair entropy in two scalar coordinates

[증명] Let \(q\in(-1,1),\ Q=1-q^2,\ f_s=(1+s q)/2\), and let \(P_s\) be the joint law of the two signed aligned fields, with sign of agreement \(s=\pm1\). Both global margins match the four moments of \(\mu\). Equality of the two energies and GOE symmetry force equal means in each individual block for the two replicas. One may symmetrize each \(P_s\) by exchanging its row coordinates; all relevant moments are preserved and its entropy increases. With \(U=(X-m)/\sqrt v,\ V=(Y-m)/\sqrt v\) define
\[
 A=E[sU]=E[sV],\quad C=E[sUV],\qquad H=\sum_s f_sD_{\rm KL}(P_s\Vert\mu\otimes\mu).
\]
In these formulas the expectation includes the sign with weights \(f_s\). The optimum scalar shifts in the two Gaussian blocks are \(z_s=(m+s\sqrt v A/(1+s q))/2\); they are one half the corresponding block means. Gaussian entropy expansion, subtracting twice the one-state field-only rate, gives \(B_0-H\), where
\[
 B_0=H_2(f_+)-\log2-\tfrac12\log Q
       +\frac{-vq^2+m\sqrt v\,q A+v q C}{Q}
       +\frac{v(1+q^2) A^2}{2Q^2}.
\]
Indeed the quadratic row contribution equals \(-(m^2+v-3\sum f_sz_s^2)/Q+q(qm^2+2m\sqrt v A+v C-3\sum f_s s z_s^2)/Q\), and the shift cost is \(-\sum_s z_s^2/2\). Both global marginals have the prescribed four moments, so their integrals against \(\log(d\mu/dx)\) are fixed even when the marginals differ from \(\mu\).

[증명] The same exponent can be read directly off the Gaussian density, independently of a shift decomposition. For the two orthonormalized spin columns, the symmetric two-by-two block has Gaussian cost one quarter of its squared Frobenius norm per spin. The perpendicular columns have cost one half. Thus, writing \(U_0=[u_1,u_2],\ G=U_0^TU_0,\ W=(A_{\rm mat}U_0)^T A_{\rm mat}U_0,\ V_0=U_0^TA_{\rm mat}U_0\), the log density has variable term \(n[-\operatorname{tr}(WG^{-1})/2+\operatorname{tr}((V_0G^{-1})^2)/4]\). The change of columns supplies \(Q^{-n/2}\) up to factors subexponential uniformly on compact overlaps away from the endpoints. In row units the only linear constraint is \(\sum_i s_i(X_i-Y_i)=0\). The two diagonal entries of \(W\) are \(m^2+v\), its off-diagonal entry is \(qm^2+2m\sqrt v A+vC\). The analogous entries of \(V_0\) are \(m\) and \(qm+\sqrt v A\). Substitution recovers \(B_0\). In applying a product entropy plane on that hyperplane the density of any one signed difference \(s_i(X_i-Y_i)\) is bounded because the tilted row density is bounded on the square. Convolution of these densities does not increase that uniform upper bound. Surface measure differs from conditioning the sum by its gradient norm \(O(\sqrt n)\). This supplies the required subexponential prefactor without assuming independent block empirical differences. The compactness and finite list of tilts give uniformity. Narrow field and energy windows follow by upper semicontinuity; where \(S=0\) the relaxed \(\Gamma\le a^2/2\) is uniformly valid.

[증명] With \(u_1,u_2\) the two spins, let \(\Pi\) project onto their span. Conditional on both initial columns, the GOE mean is \(A_{\rm mat}\Pi+\Pi A_{\rm mat}-\Pi A_{\rm mat}\Pi\); the complementary compression is independent GOE. Both cross spin-residual products equal \(A\); the residual-residual product equals \(C\). Put
\[
 K=A^2/Q,\quad B=C+qK,\quad D_1=1-K,\quad S=D_1^2+B^2,\qquad
 \mu_d=m K+2\sqrt v\,A(B-q)/Q .
\]
Specifically \(\langle w_i,(I-\Pi)w_i\rangle=D_1,\ \langle w_1,(I-\Pi)w_2\rangle=B\). The pair of Rayleigh diagonals has common mean \(\mu_d\) and covariance \((2/n)\left(\begin{smallmatrix}D_1^2&B^2\\B^2&D_1^2\end{smallmatrix}\right)\). For the mean formula take \((u_2-qu_1)/\sqrt Q\) as the only direction of \(\Pi w_1\) and evaluate the three terms of the conditional GOE mean. The two gates at \(a\) therefore contribute, relative to the two one-state gates,
\[
 \Gamma=a^2/2-(\mu_d-a)^2/(2S).
\]
This extends by the limiting Gaussian cost on the boundary when \(S=0\). In particular \(\Gamma\le a^2/2\) everywhere. The pair excess is the supremum of \(B_0+\Gamma-H\).

## Global comparison at zero and product curvature

[증명] At \(q=0\), \(B_0=v A^2/2\). Write \(S_0\) for the uniform sign. By the two conditional single-coordinate relative entropies, \(H\ge I(S_0;U)+I(S_0;V)\ge A^2\). Indeed binary relative entropy is at least half the squared conditional sign mean; Cauchy-Schwarz with \(E U^2=E V^2=1\) applies separately to each coordinate. Another estimate is \(H\ge C^2/[2(1+F_4)]\). To see it, write the difference of the expectations of \(S_0UV\) under the actual law and the independent reference using the difference of the square root densities. Its square is bounded by the squared Hellinger distance times \(2(E_{\rm actual}U^2V^2+E_{\rm ref}U^2V^2)\le2(F_4+1)\), while \(H\) dominates that squared distance. For singular measures the inequality follows by using a common dominating measure. These estimates apply to the four-moment gates.

[증명] If \(|A|\ge .12\), the bound \(vA^2/2+a^2/2-H<0\) follows from \((1-v/2)(.12)^2>a^2/2\). Otherwise let \(h=(1-.12^2)^2\), so \(h\le S\le2\) by Cauchy-Schwarz. In \(\Gamma=[a^2(S-1)+2a\mu_d-\mu_d^2]/(2S)\), drop the negative square, use \(S-1\le C^2\), and retain \(am A^2/S\le am A^2/2\). Averaging the two entropy estimates gives
\[
 B_0+\Gamma-H\le -k A^2+j|AC|-l C^2,\quad
 k=\tfrac12-v/2-am/2,\quad j=2|a|\sqrt v/h,\quad l=1/[4(1+F_4)]-a^2/(2h).
\]
The verifier finds \(k,l>0,\ 4kl-j^2>.0264\). Thus equality forces \(A=C=0\) and \(H=0\), which uniquely selects the independent product.

[증명] Near the product, the relative entropy minimized over the four-moment gates at fixed \(q,A,C\) is \(A^2+C^2/2+O((|q|+|A|+|C|)^3)\). Indeed \(A=C=0\) has the reference product for every \(q\). At \(q=0\) the centered sign observables \(s(U+V)/2,sUV\) under that reference have covariance \(\mathrm{diag}(1/2,1)\), with zero covariance against the global unsigned moment gates and the sign mass. The latter finite set has positive definite covariance after removing constants and redundant constraints, since the field has positive density on a nondegenerate interval. Bounded support permits the analytic exponential-family pressure and its local inverse. Its Legendre transform gives this local entropy formula and the dual exponential family attains it. The quadratic part of the full pair excess is
\[
 -k_0 A^2-2b_0 A C-h_0 C^2 +q(D A+v C)-v q^2,
\]
where \(k_0=1-v/2-am+a^2,\ h_0=(1-a^2)/2,\ b_0=-a\sqrt v,\ D=\sqrt v(m-2a)\). The maximum of this quadratic yields the \(q^2\) coefficient
\[
 -v+\frac{h_0D^2-2b_0Dv+k_0v^2}{4(k_0h_0-b_0^2)} .
\]
The computed value is below \(-.007643\) and \(k_0h_0-b_0^2>0\). Dropping the Rayleigh constraint makes this same coefficient exceed \(+.02564\), a discriminating sign control. Compactness of the row probability space and upper semicontinuity outside the product neighborhood give a strict gap for all sufficiently small nonzero \(|q|\): a potential issue where \(S=0\) is covered uniformly by \(\Gamma\le a^2/2\) and the significant-\(|A|\) entropy bound. Near the product the analytic finite-coordinate maximum persists by its strictly negative Hessian. This proves existence of that small overlap range, without an explicit radius. For \(|q|\ge.9997\), Hamming counting costs at most \(H_2(.00015)<.001471<J\). The global covering below connects the central and terminal analyses on its stated interval.

## Intermediate overlaps

[수치만] Optimizing over \(A,C\) and four common polynomial multipliers gives a candidate stationary branch. For each set of testing parameters the distributions are obtained from the two Gaussian blocks by adding the multipliers for the global moments and the signed fields from \(\nabla\Gamma\). The macro shifts \(z_s\) are updated from \(A\). The branch excess is negative at the sampled interior points; in particular it is \(-.00046829\) at \(q=.89\). Twelve additional initial macro coordinates per grid point provided a check for competing stationary points. Lack of an observed competitor does not bound the supremum. [Stationarity equations](rayleigh.py) · [Search](search.py) · [Multiple starts](multistart.log)

[수치만] Fixed tensor quadratures give spurious positives near \(q=1\), with discrepancies depending strongly on resolution. A conditional Gaussian integration takes \(y=z+s q(x-z)+\sqrt{1-q^2}\,u\), integrates over the permitted conditional interval in \(u\), and averages the two replica moments. At \(q=.9997\) the resulting value is about \(-.002869\) on the tracked branch. The two conditional integrations use distinct node counts and tail truncations. [Conditional evaluator](conditional.py) · [Comparison](conditional.log)

[구간산술 인증] The stationary calculations above are followed by a direct all-macrostate upper certificate throughout the middle overlaps, using affine entropy bounds and directed integration. [Global covering and translated energy interval](MIDDLE.md)
