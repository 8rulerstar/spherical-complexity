# A polynomial depth estimate and a power bound on the local deficit

[증명] Set \(D=V(e)-(2-2e)\), and \(v_c=V(e_c)\) as in the [fixed-depth calculation](../krylov-frame/PROOF.md). There exist constants \(C,\delta_0>0\) such that for \(0<\delta=e-e_c<\delta_0\),
\[
 \Sigma(e)-\underline s(e)\le C\delta^{\,2+1/8}.
\]
Constants in the positive-probability amplification may depend arbitrarily on the fixed energy. All the estimates below concern the leading exponential rate and a prefactor bounded as \(n\to\infty\) for each fixed energy. A numerical value of \(\delta_0\) is not obtained. The dependence on the auxiliary depth in the rate inequalities is essential.

## Controlling all scalar Krylov columns on one ball

[증명] Use the finite \(2\times2\) block GOE frame with \(N\) tagged diagonals per spin. Write \(z\) for its \(O(N)\) independent Gaussian and positive QR-radius coordinates, \(z_0\) for their zero/one reference values, \(p\) for the bounded list of initial row and cross Gram data, and \(p_0\) for the critical zero-cross data. Use Euclidean norms for these complex parameters and operator norms for matrices. The symmetric matrix \(A(p,z)\) has an initial, fixed-size analytic block and uniformly banded tail. The analytic coordinate choice in the frame construction therefore gives
\[
 \|A(p,z)-A(p_0,z_0)\|\le C(\|p-p_0\|+\|z-z_0\|)
\]
with an absolute \(C\), independent of \(N\). The same estimate holds for the compressed \(G=(I-uu^{\mathsf T})A(I-uu^{\mathsf T})\) and the tagged initial column \(w\), for either spin. Matrices are continued using transpose, without complex conjugation. At the reference, \(A_0\) is the sum on orthogonal subspaces of two finite Jacobi chains with diagonal \(m_c,0,\ldots\) and bonds \(\sqrt{v_c},1,\ldots\). It has norm at most 2: the positive vector \((1,\sqrt{v_c},\ldots,\sqrt{v_c})\) satisfies \(A_0 t\le2t\) componentwise, using \(m_c+v_c=2\), and the matrix has nonnegative entries. Its Hermitian compression \(G_0\) also has norm at most 2. In the tagged component \(w_0\) starts a free tail of length \(N\).

Let \(P_j(x)=U_j(x/2)\), so \(P_0=1,\ P_1=x,\ P_{j+1}=xP_j-P_{j-1}\). Define the operator \(B=[P_0(G)w,\ldots,P_{N-1}(G)w]\) acting on coefficient vectors in \(\mathbb C^N\). The reference columns are orthonormal, since the three-term recurrence walks along the free tagged tail. Write \(h=\|p-p_0\|+\|z-z_0\|\), \(\Delta=G-G_0\). The recurrence gives
\[
 P_j(G)-P_j(G_0)=\sum_{i=0}^{j-1}P_{j-1-i}(G_0)\Delta P_i(G).
\]
Group these terms by \(l=j-1-i\). Each group acting on a coefficient vector is \(P_l(G_0)\Delta B S^{l+1}\), where \(S\) is the truncated shift of norm one. Since \(\|P_j(G_0)\|\le j+1\), the initial vector discrepancy contributes at most \(C N^{3/2}h\) by Cauchy-Schwarz over columns. This yields
\[
 \|B-B_0\|\le C N^{3/2}h+C N^2h\|B\|.
\]
Take \(r=cN^{-2}\) with sufficiently small fixed \(c>0\). For \(h\le r\) this implies \(\|B-B_0\|<1/50\), uniformly in \(N\). In each prefix the bilinear Gram is within \(1/16\) of identity. Construct column \(j\)'s orthogonal residual by subtracting \(B_{<j}(B_{<j}^{\mathsf T}B_{<j})^{-1}B_{<j}^{\mathsf T} B_j\) from \(B_j\). Its bilinear squared norm stays bounded away from zero (the prefix Schur complement) and its Euclidean norm is bounded. Dividing its quadratic form of \(G\) by its bilinear norm gives exactly the \(j\)-th tagged diagonal: the columns are monic polynomials of increasing degree in \(G\) applied to \(w\). Thus the half-sum \(L=\frac12\sum_{i,j}d_{i,j}\) is holomorphic on this ball and \(|L|\le C N\). This proof uses no product of \(N\) condition numbers.

## Analytic saddle and its dependence on cross moments

[증명] The reference innovation rate \(I\) is a sum of individual convex costs, with global lower bound \(c_1\|z-z_0\|^2\) on real coordinates. Its Hessian at \(z_0\) and inverse have bounded operator norms. Its complex Hessian differs from that value by \(O(r)\) inside the ball, uniformly in the number of coordinates, since each term is scalar. The Euclidean multilinear derivatives of \(L\) of each fixed order \(j\) are bounded by \(C_j N/r^j\) on a reduced ball. Apply one-dimensional Cauchy on every complex direction, followed by polarization; the constants are independent of dimension.

Put \(r_a=c_2r^2/N\). For \(|a|\le r_a\), \(\|p-p_0\|\le c_3r\), the equation \(I_z=a L_z\) has a holomorphic solution \(z_*\) within a small fixed fraction of \(r\) of \(z_0\). For example the iteration \(z\mapsto z-I''(z_0)^{-1}(I_z-aL_z)\) has displacement \(O(|a|N/r)\) at \(z_0\) and derivative norm \(O(r+|a|N/r^2)<1/2\) there and throughout that reduced ball. For real inputs the Hessian of \(aL-I\) stays negative definite throughout a larger constant fraction of the ball. The remainder of the real innovation integral has a rate gap of order \(r^2\): outside the chosen ball the innovation probability has limsup log per spin at most \(-c_4r^2\) by the explicit rate. Also the scalar diagonal sum is bounded by \(N\|A\|\); the GOE norm tail gives \(\limsup_n n^{-1}\log E e^{2n|a|N\|A\|}\le C|a|N\), uniformly in the initial data. Cauchy-Schwarz and a smaller \(c_2\) absorb this into the gap. The saddle value has absolute value at most \(C |a|N\) on real inputs (use \(z_0\) for the lower estimate). The finite-dimensional Laplace upper and lower about the local saddle give an \(O_N(1)\) error in the log, uniform on the reduced real parameter neighborhood. Dimension factors and the \(O(N)\) losses of chi-square degrees do not enter the rate because \(n\to\infty\) at fixed \(N\). [Finite frame and density](../krylov-frame/PROOF.md)

Write \(\Psi=aL(p,z_*)-I(z_*)-Na^2/2\). Its holomorphic norm is at most \(C r^2\) on a reduced product of the \(r,r_a\) balls. From the fixed-depth reflection and product identities \(\Psi(a,p)=0\) and \(L(p,z_0)=0\) at zero cross data \(\xi\), for all admissible self moments nearby; the frame extension has the same identities. Both functions are even under simultaneous sign reversal of all cross entries. Also \(\Psi(0,p)=0\) and \(\partial_a\Psi(0,p)=L(p,z_0)\). Removing the vanishing orders by Cauchy gives, on a further reduced ball,
\[
 |\Psi-aL(p,z_0)|\le C N^2 r^{-4}|a|^2\|\xi\|^2,
 \qquad |\Psi|\le C N |a|.
\]
For example the former bound follows by scaling \(a/r_a\) and \(\xi/r\), removing their double zeros in the remainder. No assertion about eigenvalues or this saddle outside these balls is needed.

At the analytic base pair populations parameterized by \(q,e,v,b\), all maps into the finite list \(p\) have fixed, depth-independent local derivative bounds. At zero overlap all cross entries vanish identically and population self data differ from the critical values by \(O(|e-e_c|+|v-v_c|+b)\). The population function is even in \(q\). Cauchy on complex \(q,e,v,b\) disks of radius proportional to \(r\), the exact response \([q^2]L=Nv_c^2\) at the critical parameters, and the uniform norm \(CN\) give
\[
 \Psi_{\rm pop}
 \le a N v_c^2 q^2+C\left[
 N|a|r^{-3}(|e-e_c|+|v-v_c|+b)+N^2 |a|^2r^{-4}\right]q^2
 + C N |a|r^{-4}q^4.
\]
This is uniform for the real \(|q|<c_5r\). The covariance of each replica's row moments is nonsingular at criticality; its analytic implicit mean/variance matching and the two strictly concave base shift equations give those disks by the usual finite-dimensional analytic implicit function theorem. [Directional resolvent response](../edge-expansion/RESOLVENT.md)

For empirical moments within \(c_6r\) of their populations, the cost \(\Psi\) has zero gradient at zero cross data and has second derivative bounded by \(CN|a|r^{-2}\) as a function of those statistics. Thus the fluctuation is at most \(CN|a|r^{-2}(|q|T+T^2)\). The uniform base pair tail \(C e^{-cnt^2}\) and completion of the square add a rate error at most \(C N^2|a|^2 r^{-4}q^2\), with bounded prefactor, provided \(N|a|r^{-2}\) is small. On \(T>c_6r\) retain the diagonal windows; their total normalized weight is at most \(\exp[n(Na^2/2+N|a|h_0)]\), which is absorbed by the base tail of rate \(c_7r^2\). Window undo when switching the row tilts adds \(O(h_0 q^2)\). In bounding the remote term by an exponentially small contribution, use the base central mass times that tail directly; no uniform lower bound on \(\exp(n\Psi_{\rm pop})\) is needed. [Base moment concentration](../krylov-concentration/PROOF.md)

## Growing depth at fixed energy

[증명] Choose \(N=\lfloor c_8 D^{-1/8}\rfloor\), with \(c_8>0\) sufficiently small, and use the variance \(v=V(e)-D/N\) and equal diagonal tilts \(a=-2(v-d)/(Nv_c)\). All constants above precede the choice of \(c_8\). For small positive \(D\), \(N\ge2\), \(v<V\), \(v-d=D(1-1/N)\), \(N|a|=O(D)\), and \(D/r^4\le Cc_8^8\). In particular \(|a|\ll r_a\), and \(D\ll r\). At zero margin the base coefficient is \(v_c(v-d)+O(D^2)\), whereas \(aNv_c^2=-2v_c(v-d)\). The quadratic error from population drift and empirical fluctuations is \(O(D^2r^{-4})q^2\); the increased quartic term is \(O(D r^{-4})q^4\). Choose \(c_8\) so both are absorbed by half the negative quadratic and quartic margins. This gives an upper \(-c_9 D q^2-c_{10}q^4\) for the small-overlap good contribution. For \(c_5r\le|q|\le q_0\), keep the diagonal windows and use only the base bound \(C Dq^2-c_{11}q^4\). There \(D=o(r^2)\) and \(Na^2=O(D^2/N)=o(r^4)\); the extra gated weight is absorbed. The rest of the overlaps use the strict compact comparison at \(e_c\) and the Hamming bound as in the single-diagonal proof. At each fixed \(e\), choose positive margin \(b\) and window widths \(h_0\) arbitrarily small to retain every strict inequality, and to meet the required outer energy tolerance. Consequently the same bounded-ratio argument and unweighted margin/energy concentration apply. No \(N\)-uniform Paley–Zygmund constant is needed since \(N\) is fixed once \(e\) is fixed.

The single-state entropy loss due to variance retuning is \(O((D/N)^2)\), and that due to the independent diagonals is \(Na^2/4=O(D^2/N)\). This proves the bound because \(D\asymp e-e_c\). Together with the spectral estimate the deficit is at least a positive constant times \((e-e_c)^3\) and at most a constant times \((e-e_c)^{17/8}\) in the corresponding upper/lower typical-exponent sense. Sharpness of either power does not follow from these inequalities.
