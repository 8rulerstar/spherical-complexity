# A finite-chain column estimate and the trace of the tagged projection

[증명] For hollow Gaussian SK with the depth and count conventions in the [fixed-depth proof](../krylov-frame/PROOF.md), set \(D=V(e)-(2-2e)\). There exist \(C,\delta_0>0\) such that
\[
 0\le\Sigma(e)-\underline s(e)\le C (e-e_c)^{11/5},
 \qquad 0<e-e_c<\delta_0 .
\]
All constants below are independent of the chosen depth \(N\) unless indicated otherwise. The disorder-size limit is taken at each fixed \(e\) and corresponding \(N\), then the energy window shrinks. We use the [Chebyshev setup](../chebyshev/PROOF.md). The current note gives both estimates that change the resulting power.

## Column growth of a reference Chebyshev matrix

[증명] Write \(P_l(x)=U_l(x/2)\), with \(P_0=1,\ P_1=x\). The reference matrix \(G_0\) for a tagged spin has a zero initial direction, a free tail of length \(N\), and the other Jacobi chain of length \(N+1\). The latter has initial diagonal \(m_c=2-v_c\), initial bond \(\sqrt{v_c}>0\), and all remaining diagonal entries zero and bonds one. Both nontrivial chains have all eigenvalues in \((-2,2)\). Indeed the other chain admits the positive supersolution \((1,\sqrt{v_c},\ldots,\sqrt{v_c})\) at 2, with a strict inequality at its terminal site. Irreducibility and its nonnegative entries give spectral radius strictly below 2. The free chain has the same property.

[증명] Each coordinate weight of each normalized eigenvector on either of these chains is at most \(C/N\) when squared. Write the eigenvalue \(2\cos\theta\). Numbering from the free terminal boundary, the components on the \(N\) free sites are \(A\sin(h\theta)\), \(1\le h\le N\), by the eigenvector recurrence. In the other chain the remaining component is \(A\sin((N+1)\theta)/\sqrt{v_c}\), by the equation at the adjacent site. For \(x=\min(\theta,\pi-\theta)\),
\[
 \max_{1\le h\le N+1}|\sin(hx)|^2
     \le \frac C N\sum_{h=1}^N\sin^2(hx).
\]
If \(Nx\le1\), use \(\sin(hx)\ge 2hx/\pi\) on \(1\le h\le N\) and the upper \((N+1)x\) on the left. If \(1<Nx\le4\), the terms \(1\le h\le\lfloor N/4\rfloor\) already sum to at least \(cN\) for large \(N\). If \(Nx>4\), the geometric-sum estimate gives a lower bound \(N/2-1/(2\sin x)\ge (1/2-\pi/16)N\). Enlarging the constant handles small \(N\).

[증명] Apart from a perturbation of rank at most two in its initial \(2\times2\) block, the other chain is a free chain. The free eigenangles are equally spaced. Interlacing therefore bounds the number of angles within \(\beta\) of either spectral endpoint by \(C(N\beta+1)\). Combining this with the coordinate weight bound, every coordinate spectral measure has edge-angle mass at most \(C(\beta+1/N)\). For \(l\le N\), integrate
\[
 |P_l(2\cos\theta)|^2\le
 \min\big\{(l+1)^2,\;1/\sin^2\theta\big\}.
\]
Use the central edge-angle interval of width \(1/(l+1)\) and the successive dyadic annuli out to \(\pi/2\) on each side. On annulus \(j\) the contribution is at most \(C(l+1)2^{-j}\). The inner interval contributes \(O(l+1)\), also when \(l=N\). The isolated zero site satisfies \(|P_l(0)|\le1\). Hence in reference block coordinates
\[
 \sup_i\|P_l(G_0)e_i\|\le C\sqrt{l+1}.
 \tag{1}
\]

## Complex radius and bounded trace

[증명] Write \(h=\|p-p_0\|_2+\|z-z_0\|_2\) for the complex base and innovation variation. The finite frame uses only a bounded number of entries from each coordinate, and its initial block and tagged compression vary in a fixed-dimensional analytic chart. The perturbation \(\Delta=G-G_0\) therefore has \(\|\Delta\|_{\rm HS}\le Ch\) and at most a fixed number of nonzero entries in each column. The compression uses initial spin vectors supported on the initial block, so it preserves this column sparsity. Applying (1) to each supported column and summing squares gives
\[
 \|P_l(G_0)\Delta\|_{\rm HS}\le C\sqrt{l+1}\,h.
\]
Let \(B=[P_0(G)w,\ldots,P_{N-1}(G)w]\), with \(B_0\) the corresponding isometry at the reference. In the grouped Duhamel identity the summand \(P_l(G_0)\Delta B S^{l+1}\) has Hilbert-Schmidt norm at most \(C\sqrt{l+1}h\|B\|_{\rm op}\). The initial change in \(w\) contributes at most \(C N^{3/2}h\) in Hilbert-Schmidt norm even using \(\|P_l(G_0)\|\le l+1\). Thus
\[
 \|B-B_0\|_{\rm HS}\le C N^{3/2}h(1+\|B\|_{\rm op}).
\]
For \(h\le r=cN^{-3/2}\), with small absolute \(c\), this self-consistently gives \(\|B-B_0\|_{\rm HS}<1/50\), and hence the same for the operator norm. All bilinear Gram matrices of its prefixes are invertible with bounded inverse. The use of complex transpose in these formulas is valid since \(B_0\) is real and transpose preserves the operator and Hilbert-Schmidt norms.

[증명] Set \(P=B(B^{\mathsf T}B)^{-1}B^{\mathsf T}\), \(P_0=B_0B_0^{\mathsf T}\). Then \(\|P-P_0\|_{\rm HS}\le C\|B-B_0\|_{\rm HS}\le C\). This follows by subtracting the factors and using \((B^{\mathsf T}B)^{-1}-I=(B^{\mathsf T}B)^{-1}(I-B^{\mathsf T}B)\). At the reference \(P_0\) projects onto the entire tagged free tail of the finite compression, so \(G_0P_0=P_0G_0\) and \(\operatorname{tr}(G_0P_0)=0\). For \(E=P-P_0\),
\[
 P_0 E P_0=-P_0 E^2 P_0,\quad
 (I-P_0)E(I-P_0)=(I-P_0)E^2(I-P_0).
\]
These identities only require idempotence. Taking the trace in the two reference subspaces gives
\[
 |\operatorname{tr}(G_0E)|\le 2\|G_0\|\|E\|_{\rm HS}^2,\qquad
 |\operatorname{tr}(P\Delta)|\le (\sqrt N+C)\|\Delta\|_{\rm HS}.
\]
The sum of the \(N\) tagged scalar diagonals equals \(\operatorname{tr}(PG)\) by scalar Gram-Schmidt on the \(N\) Krylov columns. Equivalently this identity follows on real inputs with no breakdown and extends to the complex domain where all prefix Grams are invertible. Thus the half-sum \(L\) over both tags is holomorphic and bounded in absolute value by an absolute constant on the ball \(h\le r\).

## Local analytic saddle and the domain for the probability bound

[증명] Directional Cauchy estimates and polarization give norm bounds \(C_j r^{-j}\) on the multilinear derivatives \(D^jL\) for each fixed \(j\) on a smaller Euclidean ball. The dimension of the innovations does not enter. The coordinatewise innovation rate \(I\) has uniformly positive Hessian at \(z_0\) and Lipschitz Hessian with a uniform constant there. The contraction for \(I_z=aL_z\) on a reduced complex ball therefore gives an analytic saddle for \(|a|\le c_1r^2\) and \(\|p-p_0\|\le c_2r\), with \(\|z_*-z_0\|\le C|a|/r\). The normalized analytic value \(\Psi=aL(p,z_*)-I(z_*)-Na^2/2\) has norm at most \(C r^2\) on this product, since \(Nr^4\le C r^2\).

[증명] For the actual real integral we only require \(|a|N=o(r^2)\). Outside the local \(z\)-ball, the original rate is at least \(c_3r^2\) since \(I\ge c\|z-z_0\|_2^2\). At each fixed \(N\) the finite independent Gaussian and chi variables give this tail rate by their densities and exponential tightness. Equivalently, their Euclidean distance is \(O(n^{-1/2})\)-Lipschitz in independent standard Gaussian coordinates and has mean tending to zero as \(n\to\infty\) at that \(N\). The conditional GOE norm estimate and Cauchy-Schwarz charge \(O(N|a|)\) for weighting the tail, absorbed under this real-parameter condition. Integration at the interior saddle gives the log prefactor \(O_N(1)\). The larger \(|a|\) analytic domain above supplies Cauchy bounds for the saddle function; an identification with the real integral on that whole domain is unnecessary.

[증명] Reflection of the cross-Gram coordinates \(\xi\), and vanishing of the normalized saddle at \(\xi=0\), hold as in the finite frame. Removing the zero of order two in \(a\) and order two in \(\xi\), with the complex radii just proved, gives
\[
 |\Psi-aL(p,z_0)|\le C a^2 r^{-4}\|\xi\|^2,\qquad
 |\Psi|\le C|a|.
\]
The empirical-moment Hessian in the good chart is at most \(C|a|r^{-2}\), and the gradient at paired populations is at most \(C|a|r^{-2}|q|\). At the base populations and for \(|q|\le c_4 r\), the quadratic coefficient of \(L\) at criticality is \(Nv_c^2\). The error from changing \((e,v,b)\) is \(O(r^{-3}(|e-e_c|+|v-v_c|+b))\), and the even Taylor remainder is \(O(r^{-4}q^4)\), by the same Cauchy estimates on the population map. Gaussian integration of the base moment fluctuations adds at most \(C a^2r^{-4} q^2\) to the rate. On deviations larger than \(c_5r\), retaining the \(N\) diagonal windows bounds the extra exponent by \(Na^2/2+N|a|h_0\), against a base tail cost \(c_6r^2\). The other fixed-overlap prefactors and row tilt transfers are unchanged. [Empirical fluctuation lemma](../krylov-concentration/PROOF.md)

## Powers at the chosen depth

[증명] Choose \(N=\lfloor c_7 D^{-1/5}\rfloor\), \(v=V(e)-D/N\), \(a=-2(v-d)/(Nv_c)\) with \(d=2-2e\). Then \(Na^2=O(D^2/N)\) and \(N|a|=O(D)=o(r^2)\), so the actual real saddle is covered. The leading base plus diagonal quadratic rate is \(-v_cD(1-1/N)+O(D^2)\). At \(b=0\), the quadratic error from parameter drift, the saddle correction and empirical fluctuations is at most
\[
 C\big(|a|D r^{-3}+a^2r^{-4}\big)
 \le C D^2(N^{7/2}+N^4)=o(D).
\]
The quartic error satisfies \(C|a|r^{-4}\le C D N^5\le C c_7^5\). Decrease \(c_7\) to retain a fixed fraction of the original strict negative quartic. On the rest of the small-overlap range \(|q|\ge c_4 r\), use \(D=o(r^2)\), \(Na^2=o(r^4)\) to absorb all errors into the base negative quartic while retaining the diagonal windows. The fixed exterior and Hamming comparisons persist. The positive margin and auxiliary widths may be chosen as small as needed at each \(D\). The local count amplification in the Rayleigh proof now applies, and the row entropy loss \(O(D^2/N^2)\) plus the diagonal loss \(O(D^2/N)\) yields the asserted exponent \(11/5\) because \(D\asymp e-e_c\). This upper bound on the deficit can be combined with the spectral cubic lower bound on it. The two powers differ.

[수치만] A complex symmetric, non-Hermitian finite-matrix replay checks the grouped Duhamel identity, the bilinear Gram condition and the trace inequality, at both \(N^{-2}\) and \(N^{-3/2}\) scales for four matrix sizes. At a larger perturbation the same Gram test fails. The power bound uses the dimension estimates above. [Code](../chebyshev/replay.py) · [Output](../chebyshev/replay.log)
