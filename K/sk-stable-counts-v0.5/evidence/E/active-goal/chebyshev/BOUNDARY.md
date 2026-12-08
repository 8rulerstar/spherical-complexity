# Exploiting the boundary support of the row-data perturbation

[증명] Let \(D=V(e)-(2-2e)\) and \(h=e-e_c>0\). For all sufficiently small \(h\) the local high-probability deficit obeys
\[
 0\le\Sigma(e)-\underline s(e)\le C h^{9/4}.
\]
The finite-depth frame, restricted windows and the order of limits are those in the [joint-ball proof](PROOF.md). We use its refinement on the [Hilbert-Schmidt ball and trace](../depth-uniform/POWER.md). Two different radii are needed. The pressure involving a fluctuating GOE frame is used on its original joint ball of radius \(r=cN^{-3/2}\). A larger radius estimates only the coefficient linear in the tilting parameter, with every innovation frozen to its reference value. All constants below are independent of \(N\), apart from the permissible prefactor at fixed energy.

## The bare linear coefficient on a larger ball

Write \(G_0\) for the critical tagged compression, \(z_0\) for the reference block innovations, \(p_0\) for the critical row Gram data, and \(G=G(p,z_0)\). When only \(p\) varies, every entry of \(\Delta=G-G_0\) outside a fixed initial block of rows and columns is zero. The same block contains \(w-w_0\). Indeed the initial basis has four vectors, and compressing with either spin projector affects at most the adjacent block as well. Let \(\Pi\) project onto a fixed initial segment containing all these entries. In the critical free tagged chain, \(P_j(G_0)w_0\) is exactly its \(j\)-th coordinate vector. Hence \(\Pi P_j(G_0)w_0=0\) except at a bounded number of initial indices.

For \(0\le j<N\) and any pair of coordinate vectors, the reference column estimates give
\[
 |\langle e_a,P_j(G_0)e_b\rangle|\le C\log(2N),\qquad
 \|P_j(G_0)e_a\|\le C\sqrt{j+1}.
\]
For the entry bound use the total variation of the mixed spectral measure on each edge-angle band, at most the geometric mean of the two diagonal masses by Cauchy-Schwarz. Each diagonal mass within angle \(\beta\) of an endpoint is at most \(C(\beta+1/N)\) from the sine-eigenvector and interlacing estimates in the trace proof. Integrating \(\min(j+1,1/|\sin\theta|)\) on dyadic bands gives at most \(C\) per band and \(O(\log(2N))\) in all. The isolated zero site satisfies the displayed bound directly.

Set \(b_j=P_j(G)w\), \(t_j=\Pi b_j\), and \(h_p=\|p-p_0\|\). The Duhamel recurrence restricted to the initial segment is
\[
 t_j=\Pi P_j(G_0)w+
       \sum_{i=0}^{j-1}\Pi P_{j-1-i}(G_0)\Pi\,\Delta\,t_i.
\]
The sum of the norms of the forcing terms over \(j<N\) is at most \(C(1+N\log(2N)h_p)\); the \(w_0\) term is supported on boundedly many \(j\). The sum of the norms of the convolution kernels is at most \(CN\log(2N)h_p\). For complex \(h_p\le R=c'/[N\log(2N)]\) the latter is below \(1/2\). The \(\ell^1\) convolution inequality gives \(\sum_{j<N}\|t_j\|\le C\).

Return to full columns. The \(\ell^2\) norm over \(j<N\) of the initial discrepancy \(P_j(G_0)(w-w_0)\) is bounded by \(CN h_p\) using the second column estimate, the bounded support and \(\sum_{j<N}(j+1)=O(N^2)\). The kernel sequence \(P_l(G_0)\Pi\Delta\) has \(\ell^2\) operator norm at most \(CN h_p\) by the same calculation. Convolution against the bounded \(\ell^1\)-norm of \(t\) gives
\[
 \|[b_0,\ldots,b_{N-1}]-B_0\|_{\rm HS}\le CN h_p .
\]
For small \(c'\), every prefix Gram is invertible and the projection and trace estimate of the joint-ball proof applies. The term \(|\operatorname{tr}(P\Delta)|\) is bounded by \(C\sqrt N h_p\). Thus the *bare* half-sum \(L(p,z_0)\) of all scalar diagonals is holomorphic and bounded by \(C\) on the larger ball \(R\).

## The two radii give a power estimate

[증명] Continue to evaluate the actual central pair mass only for \(|q|<c_1r\). The bare term has \(q^2\) coefficient \(Nv_c^2\) at criticality and zero constant term for every admissible self datum at zero cross data. Population maps into \(p\) are analytic with uniform bounds independent of \(N\). Cauchy on radius \(c_2R\) bounds the error in its \(q^2\) coefficient by \(C R^{-3}(|e-e_c|+|v-v_c|+b)\) and the even remainder by \(C R^{-4}q^4\). For \(\Psi-aL\) retain the joint-ball estimate \(C a^2 r^{-4}q^2\): the local analytic saddle exists for \(|a|\le c_3r^2\), has norm \(O(r^2)\), and its remainder has double zeros in \(a\) and cross data. The actual real global tail and finite-dimensional bounded prefactor require only \(N|a|\ll r^2\) at the chosen trial. Empirical row fluctuations cost another \(C a^2r^{-4}q^2\) since \(\Psi\) on the joint ball is bounded by \(C|a|\) at admissible \(a\).

Choose \(N=\lfloor c_4 D^{-1/4}\rfloor,\ v=V-D/N,\ a=-2(v-2+m)/(Nv_c)\). The base and linear central terms have total quadratic coefficient \(-v_c(v-2+m)+O(D^2)\), bounded above by \(-c_5D\). The drift correction divided by \(D\) is \(O(DN^2\log^3(2N))=o(1)\). The combined quadratic error from the joint saddle and moments divided by \(D\) is \(O(DN^4)\), made arbitrarily small by choosing \(c_4\) small. The quartic error is \(O(DN^3\log^4(2N))=o(1)\), absorbed by the strictly negative base quartic. Also \(N|a|\ll r^2\) and \(D\ll r\). For \(|q|\ge c_1r\) in the central range, the original quadratic-plus-negative-quartic upper with the windows retained suffices: \(D/r^2=O(D N^3)=o(1)\) and \(Na^2/r^4=O(D^2N^5)=o(1)\). Larger overlaps and the Hamming tail use the fixed original compact gap. Take a positive margin and arbitrarily small row and diagonal window widths at each fixed depth as before. The single-state loss is \(O(D^2/N)=O(h^{9/4})\). This argument gives an existence radius and a multiplicative constant; it supplies no numerical lower at a specified nonzero \(h\).
