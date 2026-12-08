# Different analytic radii for row data and Gaussian innovations

[증명] For sufficiently small \(0<\delta=e-e_c\), with the local high-probability convention of the [Rayleigh proof](../rayleigh/PROOF.md),
\[
 0\le \Sigma(e)-\underline s(e)\le C\delta^{7/3}.
\]
The constants \(C,\delta_0\) are independent of the energy in this one-sided interval. No numerical value for either constant is supplied. We work with \(N\) tagged scalar diagonal steps and take \(n\to\infty\) with \(N=N(e)\) fixed. We use the finite-frame and local concentration estimates described in the [frame proof](../krylov-frame/PROOF.md) and the [symmetric-radius argument](POWER.md).

## Reference kernel at both endpoints

[증명] In the reference tagged compression \(G_0\), there is an isolated zero site, a free chain of length \(N\) and the other critical chain indexed \(0,\ldots,N\). The latter has initial diagonal \(m=2-v\), bond \(t_0=\sqrt{v}\), and all subsequent diagonals zero and bonds one, \(v=v_c\in(0,1)\). Write \(P_l(x)=U_l(x/2)\). There is a constant \(C\) such that
\[
  |(P_l(G_0))_{ij}|\le C,\qquad
  \|P_l(G_0)e_i\|_2\le C\sqrt{l+1}\qquad(0\le l\le N)
  \tag{1}
\]
for all sites of these finite chains, including their endpoints.

[증명] To prove the entry estimate, use the formal parameter \(x\). The generating matrix is \(\sum_{l\ge0}P_l(G_0)x^l=(I-xG_0+x^2 I)^{-1}\). A length-\(h\) free block has determinant \(F_h=1+x^2+\cdots+x^{2h}\). For the critical chain the leading principal determinant of length \(i\ge1\) is
\[
 D_i=(1-mx+x^2)F_{i-1}-v x^2 F_{i-2}
     =\frac{A-x^{2i}B}{1+x},\quad
 A=1-(1-v)x,\quad B=(1-v)-x ,
\]
with \(F_{-1}=0,\ D_0=1\). This follows by the determinant recurrence, using \(m+v=2\) in the factorization. For \(i\le j\) the inverse entry equals
\[
 x^{j-i}(t_i\cdots t_{j-1})D_i F_{N-j}/D_{N+1}.
\]
Cutting the tridiagonal minor at the path \(i,\ldots,j\) yields this cofactor formula. Modulo \(x^{2N+2}\), \(D_i/D_{N+1}=1-x^{2i}B/A\) for \(i>0\), while \(D_0/D_{N+1}=(1+x)/A\). Both have uniformly bounded sums of absolute coefficients, since \(0<1-v<1\). Multiplying by \(F_{N-j}\), whose coefficients are bounded by one, gives the claimed entry bound. For the free chain, \(F_i/F_N\equiv 1-x^{2i+2}\) modulo \(x^{2N+2}\), and the same cofactor argument applies (the free diagonal inverse entry uses the corresponding free left and right minor sizes). The isolated site contributes the coefficient of \((1+x^2)^{-1}\). Each column of a degree-\(l\) polynomial in these nearest-neighbor chains has at most \(2l+1\) nonzero entries. This proves the norm bound in (1).

## Two independent perturbation scales

[증명] Use Euclidean norms \(h_p=\|p-p_0\|,\ h_z=\|z-z_0\|\) on the complex row data and innovation coordinates. The Gram coordinates put the two initial spin vectors on the initial two sites and both residuals on the initial four. With \(z=z_0\), varying \(p\) therefore changes the tagged compression to \(G_b=G_0+E\) and \(w=w_0+\Delta w\), where \(E=\Pi E\Pi,\ \Delta w=\Pi\Delta w,\ \|E\|+\|\Delta w\|\le C h_p\). Here \(\Pi\) is a fixed coordinate projection on boundedly many initial sites. The compression of \(A\) by \(I-uu^{\mathsf T}\) only changes this initial block since the two known columns \(Au_i\) lie in the four-dimensional starting span.

[증명] Take \(h_p\le c_p/N\). For the perturbed boundary sequence \(y_j=\Pi P_j(G_b)w\), the discrete Duhamel identity gives
\[
 y_j=\Pi P_j(G_0)(w_0+\Delta w)
        +\sum_{i<j}\Pi P_{j-1-i}(G_0)\Pi E\,y_i .
\]
The reference sequence \(\Pi P_j(G_0)w_0\) has bounded \(\ell^1\) norm in time \(0\le j<N\): its tagged free columns walk successively through distinct sites, of which \(\Pi\) contains only a fixed number. The \(\Delta w\) term has time \(\ell^1\) norm at most \(CNh_p\), by (1) on the bounded support. The convolution-kernel \(\ell^1\) norm in operator norm is at most \(CNh_p\). Taking \(c_p\) small therefore gives \(\sum_{j<N}\|y_j\|\le C\). For the full matrix of \(N\) columns \(B_b=[P_j(G_b)w]\), the initial-vector difference contributes at most \(CN h_p\) in Hilbert-Schmidt norm by (1) and support of \(\Delta w\). In the Duhamel difference the kernel norms into the full chain are bounded by \(C\sqrt{l+1}h_p\). Their time \(\ell^2\) norm is at most \(CNh_p\). Convolution with the bounded time \(\ell^1\) norm of \(y\) gives
\[
 \|B_b-B_0\|_{\rm HS}\le CN h_p .
\]

[증명] The same recurrence with any coordinate \(e_i\) in place of \(w\) gives \(\sup_{j<N}\|\Pi P_j(G_b)e_i\|\le C\), using the reference entry bound and the same small \(\ell^1\) convolution norm, now acting on \(\ell^\infty\). Away from the boundary its Duhamel correction has size at most \(C h_p\sum_{l<j}\sqrt{l+1}\le C\sqrt{j+1}\) because \(Nh_p\) is bounded. Thus \(\|P_l(G_b)e_i\|\le C\sqrt{l+1}\) uniformly also for the complex boundary-perturbed background. No spectral decomposition of that complex matrix is needed.

[증명] At this fixed \(p\) the innovation perturbation \(G-G_b\) has Hilbert-Schmidt norm \(O(h_z)\) and bounded column support. The preceding uniform column bound gives \(\|P_l(G_b)(G-G_b)\|_{\rm HS}\le C\sqrt{l+1}h_z\). The grouped Duhamel identity therefore gives, for the full column matrix \(B\),
\[
 \|B-B_b\|_{\rm HS}\le C N^{3/2}h_z\|B\|_{\rm op}.
\]
Choose independent radii \(r_p=c_p/N,\ r_z=c_z/N^{3/2}\) with both constants sufficiently small. Then \(\|B-B_0\|_{\rm HS}<1/50\), all prefix bilinear Gram matrices have bounded inverses, and the full tagged projection satisfies \(\|P-P_0\|_{\rm HS}\le C\). As \(P_0\) reduces \(G_0\), its trace identity bounds the half-sum \(L\) of both tagged paths by an absolute constant on this whole product of complex balls. In detail, each trace change is at most \(2\|G_0\|\|P-P_0\|_{\rm HS}^2+(\sqrt N+C)\|G-G_0\|_{\rm HS}\), and the reference trace is zero. [Trace projection proof](POWER.md)

## Rate estimates

[증명] The local saddle equation \(I_z=aL_z\) thus has a holomorphic solution for \(|a|\le c r_z^2,\ \|p-p_0\|\le c' r_p\), with real integral identification below. Directional Cauchy bounds in \(z\) give displacement \(O(|a|/r_z)\) and a contraction since \(|a|\|L_{zz}\|\le C|a|/r_z^2\). The normalized saddle \(\Psi=aL(p,z_*)-I(z_*)-Na^2/2\) has norm \(O(r_z^2)\) there. Reflection, the product saddle at zero cross coordinates \(\xi\), and \(\Psi_a|_{a=0}=L(p,z_0)\) give
\[
 |\Psi-aL(p,z_0)|\le C a^2 r_z^{-2}r_p^{-2}\|\xi\|^2,\qquad
 |\Psi|\le C|a| .
\]
Indeed the remainder has a double zero in \(a\) and in \(\xi\). The scales in the bound are \(O(r_z^2)/(r_z^2)^2/r_p^2\). The field-moment Hessian is \(O(|a|r_p^{-2})\) on reduced neighborhoods. At the population its gradient is \(O(|a|r_p^{-2}|q|)\). Both statements use the chart on the fixed number of row moments with variances bounded away from zero.

[증명] There exists an absolute \(c_0>0\) such that the actual real integral has log equal to the saddle value times \(n\) plus \(O_N(1)\) if \(N|a|\le c_0 r_z^2\). Outside the local innovation ball the original probability has rate at least \(c_1 r_z^2\), since the sum of the Gaussian and radial costs dominates \(c\|z-z_0\|_2^2\). At each fixed \(N\) this gives the claimed exponential tail, with the correct chi degrees, from the explicit densities. The spectral norm bound and Cauchy-Schwarz yield weighted tail exponent at most \(-c_1 r_z^2/2+C_1N|a|\). Testing \(z_0\) in the local integral gives exponent at least \(-C_2 N|a|\), including its normalization for small \(a\). Thus \(N|a|\le c_1 r_z^2/[4(C_1+C_2+1)]\) suffices for strict exponential separation. Local Laplace integration retains its bounded prefactor. Only a sufficiently small constant ratio is required, and only on the real parameters used by the count.

[증명] On \(|q|\le c r_p\), analytic population variation and the fixed-depth coefficient \(Nv_c^2\) give a rate contribution \(aNv_c^2q^2\) with quadratic errors bounded by
\[
 C\{ |a| (|e-e_c|+|v-v_c|+b)r_p^{-3}
        +a^2(r_z^{-2}r_p^{-2}+r_p^{-4})\}q^2.
\]
The latter term \(C a^2 r_p^{-4}q^2\) comes from completing the square against the Gaussian tail of the empirical row moments. The quartic remainder is \(C|a|r_p^{-4}q^4\). Outside a \(c'r_p\) empirical-moment neighborhood keep the \(N\) diagonal windows; the extra pair weight costs at most \(Na^2/2+N|a|h_0\), compared to a tail cost \(c''r_p^2\). These bounds use the same canonical row tilts and strictly negative base quartic as the preceding lower estimates.

[증명] With \(d=2-2e\), take \(N=\lfloor \lambda D^{-1/3}\rfloor,\ v=V(e)-D/N,\ a=-2(v-d)/(Nv_c)\). Then \(D N^3\le\lambda^3,\ N|a|\le 2D/v_c\). Choose \(\lambda>0\) sufficiently small to satisfy the real tail condition above and to absorb the curvature errors. The combined leading quadratic coefficient is \(-v_cD(1-1/N)+O(D^2)\). At \(b=0\) the other quadratic errors are \(O(D^2N^2+D^2N^3)\) and the extra quartic coefficient is \(O(DN^3)\). Decreasing \(\lambda\) keeps fixed fractions of the negative quadratic and quartic margins. For \(c r_p\le |q|\le q_{\rm fix}\) use the gated pair upper and \(D=o(r_p^2)\), \(Na^2=o(r_p^4)\). The fixed exterior and Hamming comparisons persist. Positive margin and thin fixed windows may be chosen arbitrarily small at each energy, which permits the usual positive-probability to high-probability transfer after dropping the moment and diagonal gates. The raw entropy loss is bounded by \(O(D^2/N^2+Na^2)=O(D^2/N)\), proving the assertion because \(D\asymp e-e_c\). The spectral upper bound yields a cubic lower estimate on the deficit, leaving different powers.

[수치만] The replay checks every reference entry at all times \(0,\ldots,N\) including pairs of opposite endpoints, for chains of lengths up to 21. Changing the numerator in the boundary formula fails. For four frame sizes it also checks the bilinear Gram after simultaneously applying complex symmetric boundary and bulk perturbations on their respective scales. Enlarging both perturbations causes the same \(1/16\) check to fail. [Replay](continuants.py) · [Output](continuants.log)

    python3 -B continuants.py
