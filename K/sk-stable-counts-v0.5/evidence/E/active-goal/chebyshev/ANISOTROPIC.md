# Boundary propagation for two unequal perturbation radii

[증명] In the local energy-window convention of the SK count, write \(D=V(e)-(2-2e)\asymp e-e_c\). There are \(C,\eta>0\) such that
\[
 0\le \Sigma(e)-\underline s(e)\le C(e-e_c)^{7/3},
 \qquad e_c<e<e_c+\eta .
\]
We use the conditional Gaussian frame and concentration in [the finite-depth count](../krylov-frame/PROOF.md) and [the empirical row proof](../krylov-concentration/PROOF.md). The size limit is taken at each fixed energy and depth. The constants \(C,\eta\) below are existential. They provide no specified-energy numerical bound.

## Propagation from a boundary site

Use \(P_j(x)=U_j(x/2)\) and the finite reference compression \(G_0\) and bounded initial coordinate projection \(\Pi\) of [the boundary estimate](BOUNDARY.md). For either chain, every \(0\le l<N\), and every coordinate \(k\),
\[
 \|\Pi P_l(G_0)e_k\|\le C,\qquad \|P_l(G_0)e_k\|\le C\sqrt{l+1}.
\]
The second assertion is the eigenangle estimate in [the column proof](../depth-uniform/POWER.md). Here is a half-line proof of the sharper initial-coordinate estimate.

For the other channel extend the constant terminal coefficients by a free half-line. Its Jacobi matrix \(J\) has initial diagonal \(m_c=2-v_c\), squared bond \(v_c\in(0,1)\), subsequent zeros and unit bonds. Put \(x=y+y^{-1}\). The boundary resolvent is \(H=1/(x-m_c-v_c y)=y/[(1-y)(1-(1-v_c)y)]\). The other entries in row zero are \(H\sqrt{v_c}\,y^k\) for \(k\ge1\), by the homogeneous tail recurrence and symmetry. Since \((xI-J)^{-1}=y\sum_{l\ge0}P_l(J)y^l\), the boundary-to-any entries of \(P_l(J)\) are bounded by \(C\) for every \(k,l\), from the convolution of a constant with a geometric sequence. The free channel follows from \(H=y\). The isolated direction satisfies \(|P_l(0)|\le1\).

Cutting the bond after \(N\) sites changes no signal from coordinate zero in degree below the distance from zero to that bond. For \(l\le N+C_0\) there are at most \(C_0+O(1)\) additional recurrence steps after that distance. More explicitly, in the Duhamel sum between \(J\) and the operator obtained by deleting the bond, every term contains the deleted bond applied to \(P_i(J)e_0\). Those vectors vanish on the two affected sites up to length minus one, and for all remaining \(i\) their projections there are bounded by the half-line calculation. The remaining factor is \(P_{l-1-i}\) of the cut operator at bounded degree and bounded norm. This proves the same uniform bound for the finite chain through degree \(N+C_0\). Each fixed initial coordinate \(e_h\) equals \(\pi_h(J_{\rm fin})e_0\) for a fixed polynomial of degree \(h\), with coefficients depending only on the initial coefficients. The Chebyshev product identity expresses \(\pi_hP_l\) as a bounded linear combination of \(P_i\) of degree at most \(l+h\). This proves the asserted uniform estimate throughout \(\Pi\).

## Vary the base, then the innovations

Let \(G_p=G(p,z_0)\); \(G_p-G_0=\Pi(G_p-G_0)\Pi\) has norm \(O(h_p)\) for \(h_p=\|p-p_0\|\), and the change of initial vector \(w\) is supported there. Consider the complex ball \(h_p<R=c/N\). In the projected Duhamel equation the convolution kernels have total norm at most \(CNh_p<1/2\). For \(t_i=\Pi P_i(G_p)w\) the projected forcing from \(w_0\) is supported at a bounded number of times; the forcing from \(w-w_0\) has sum \(O(Nh_p)\). Hence \(\sum_{i<N}\|t_i\|\le C\). Returning to full columns and using \(\sum_{l<N}(l+1)=O(N^2)\) in the \(\ell^1\)-to-\(\ell^2\) convolution yields \(\|B_p-B_0\|_{\rm HS}\le CNh_p\), where \(B_p=[P_l(G_p)w]_{0\le l<N}\). If the initial vector is instead \(e_k\), its projected forcing is bounded in \(\ell^\infty\) by the preceding boundary lemma. The same kernel therefore gives \(\sup_{i<N}\|\Pi P_i(G_p)e_k\|\le C\). The full Duhamel equation now gives
\[
 \|P_l(G_p)e_k\|\le C\sqrt{l+1}
       +C h_p(l+1)^{3/2}\le C'\sqrt{l+1}
\]
on the complex base ball. This argument uses the real reference spectrum only.

Let \(h_z=\|z-z_0\|<r=c'N^{-3/2}\) in the conditional GOE block coordinates. The matrix difference \(G(p,z)-G_p\) has bounded column sparsity and Hilbert-Schmidt norm \(O(h_z)\), uniformly in the stated \(p\)-domain. In the chart \(w\) is fixed by \(p\). Group the Duhamel terms by lag as in the column proof, now about \(G_p\). The displayed column estimate gives \(\|B-B_p\|_{\rm HS}\le CN^{3/2}h_z\|B\|_{\rm op}\). With small \(c,c'\) the two differences give \(\|B-B_0\|_{\rm HS}<1/25\) on the whole product. All bilinear prefix Grams are invertible there. The trace estimate for the full tagged prefix uses \(P_0G_0=G_0P_0\), \(\operatorname{tr}(P_0G_0)=0\) and gives \(|L(p,z)|\le C\) for the half-sum of the two scalar diagonal traces; the term from perturbing \(G\) is \(O(\sqrt N(h_p+h_z))\).

## Cost of the tilted count

Apply Cauchy estimates separately in \(p,z\). The innovation saddle with normalization \(\Psi=aL(p,z_*)-I(z_*)-Na^2/2\) exists on \(\|p-p_0\|\le c_1 R,\ |a|\le c_2 r^2\), and has norm \(|\Psi|\le C r^2\) there. The contraction in \(z\) only differentiates in the \(z\) variables. Reflection of all cross data \(\xi\) and \(\Psi(a,p_{\rm self},0)=L(p_{\rm self},0,z_0)=0\) give the product estimate
\[
 |\Psi-aL(p,z_0)|\le C a^2r^{-2}R^{-2}\|\xi\|^2,\qquad
 |\Psi|\le C|a|.
\]
Restrict to real trials with \(N|a|\le c_3r^2\). Outside a reduced innovation ball the independent Gaussian and chi coordinates charge at least \(c_4r^2\) in the rate. Cauchy-Schwarz with the conditional GOE norm gives at most \(C N|a|\) additional cost; choosing \(c_3\) small absorbs it. This only requires a sufficiently small ratio. On the smaller saddle neighborhood the normalized integral has bounded prefactor at each fixed \(N\). On the rest of the reduced ball strict local convexity applies.

For \(|q|<c_5R\) take the empirical row Gram in a smaller \(p\)-ball. The moment-concentration comparison adds \(O(a^2R^{-4}q^2)\), because the perturbation has gradient \(O(|a|R^{-2}|q|)\) there at the population point and Hessian \(O(|a|R^{-2})\). The complement pays \(c_6R^2\) in the rate, against the hard-window weight \(Na^2/2+N|a|h_0\). The linear bare coefficient is \(Nv_c^2q^2\) at criticality; its drift is \(O(R^{-3}Dq^2)\) and its remainder \(O(R^{-4}q^4)\), by Cauchy on the base ball, initially at zero margin. Pick
\[
 N=\lfloor c_7D^{-1/3}\rfloor,\quad v=V(e)-D/N,\quad
 a=-2(v-2+2e)/(Nv_c).
\]
The combined leading quadratic coefficient is \(-v_cD(1-1/N)+O(D^2)\). The three quadratic errors divided by \(D\), respectively from linear-coefficient drift, innovation saddle and empirical fluctuations, are at most
\[
 C D N^2,\qquad C D N^3,\qquad C D N^2 .
\]
The quartic error has coefficient \(C|a|R^{-4}\le C D N^3\). Choose \(c_7\) small enough for the quadratic and quartic errors to be absorbed, and for \(N|a|\le c_3r^2\). For \(c_5R\le|q|\) still near zero, the base negative quartic absorbs both \(Dq^2\) and the window tilt cost since \(D/R^2=O(DN^2)\to0,\ Na^2/R^4=O(D^2N^3)\to0\). At larger overlaps use the original compact gap and Hamming bound. Choosing the positive margin and window widths sufficiently small at each fixed energy preserves these comparisons. The squared row displacement and the single-state diagonal cost are \(O(D^2/N^2)\) and \(O(D^2/N)\), respectively. The latter yields the claimed energy power.

[증명] A separate finite-continuant calculation checks the uniform boundary kernels and the two radii. [Finite-chain argument](../depth-uniform/ANISOTROPIC.md)
