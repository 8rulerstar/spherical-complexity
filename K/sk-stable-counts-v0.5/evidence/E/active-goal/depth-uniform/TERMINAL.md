# The terminal monic coefficient of a finite Krylov frame

[증명] On the mixed complex balls \(r_p=c/N,\ r_z=c/N^{3/2}\) in the [continuant proof](ANISOTROPIC.md), the half-sum \(L\) of the \(N\) scalar diagonals per tag satisfies \(|L|\le C/N\). Here the finite compression contains two initial spin sites and exactly \(N\) layers of two residual-frame coordinates. Its size is \(2+2N\). This convention is important at the terminal site. The bound gives a typical deficit upper of order \(D^{5/2}\) by a single choice of tilt without an overlap-dependent diagonal trial.

## A terminal polynomial identity

[증명] For one tag put \(b_j=P_j(G)w\) for \(0\le j\le N\), using the monic reference polynomials \(P_j(x)=U_j(x/2)\). Set \(B=[b_0,\ldots,b_{N-1}]\), \(f=b_N\), and write \(\iota\) for the last coordinate vector in the \(N\)-column index set. The general identity is
\[
 \sum_{j=1}^N d_j=\iota^{\mathsf T}(B^{\mathsf T}B)^{-1}B^{\mathsf T}f.
 \tag{1}
\]
For a direct proof, let \(P_N(x)-\sum_{j=0}^{N-1}t_j P_j(x)\) be the monic polynomial producing a vector orthogonal to all \(B\) columns. Its coefficients \(t\) solve the indicated Gram system. It is the characteristic polynomial of the compression to the Krylov space: orthogonal scalar recurrence gives the determinants of the successive tridiagonal principal minors. This remains true if the outgoing scalar norm past the last site is zero. The monic \(P_N\) has zero degree-\((N-1)\) coefficient, so the negative degree-\((N-1)\) coefficient of the orthogonal polynomial is \(t_{N-1}\), equal to the trace of the compression. On the real positive-Gram chart this proves (1), which also follows on the complex chart by analytic continuation. Equivalently use bilinear Gram-Schmidt directly since all prefix Grams are invertible.

[증명] At the independent reference, \(G_0\) on the tagged lane is the full **length-\(N\)** free path. Thus \(P_j(G_0)w_0=e_{j+1}\) for \(j<N\), while \(P_N(G_0)w_0=0\), by the missing right neighbor in the recurrence. Denote \(e_N\) on that path by \(e_{\rm term}\), a unit coordinate vector in the full frame. For the perturbed frame \(e_{\rm term}^{\mathsf T}b_j=0\) for \(0\le j<N-1\) exactly: a vector initially in the spin sites and residual layer zero reaches at most layer \(j\) after \(j\) matrix applications. For bounded small \(N\) it suffices to enlarge the absolute constants; we use \(N\ge2\).

## Terminal vector and its dual

[증명] Put \(G_b=G(p,z_0)\) for the boundary-only matrix and \(\Delta=G-G_b\) for the banded innovation part. The [continuant argument](ANISOTROPIC.md) gives \(\|B-B_0\|_{\rm HS}\le C\). In addition to its column bound for \(P_l(G_b)\), that argument gives an entry bound \(|(P_l(G_b))_{ij}|\le C\) for \(l\le N\): evaluate Duhamel at a single coordinate, using the bounded reference entries, bounded boundary entries of \(P_j(G_b)e_i\), and \(Nh_p\le c\). At each time \(j\le N\), the boundary-only perturbation of \(b_j\) has Euclidean norm at most \(C\sqrt N h_p\) and each individual entry moves by at most \(C h_p\). Indeed the boundary sources in its Duhamel formula have total time \(\ell^1\) norm \(O(h_p)\), and the initial variation is also supported on boundedly many boundary sites.

[증명] For the full \(B\), the sparse columns of \(\Delta\) yield
\[
 \left(\sum_{i=0}^{N-1}\|\Delta b_i\|_1^2\right)^{1/2}\le C h_z .
\]
For the reference columns this follows by summing the squared column \(\ell^1\) norms of \(\Delta\), each bounded by a constant times its column Euclidean norm. For the remaining matrix \(B-B_0\) use \(\|\Delta x\|_1\le(\sum_j\|\Delta_{\cdot j}\|_1^2)^{1/2}\|x\|_2\le C h_z\|x\|_2\), then its Hilbert-Schmidt bound. Duhamel on the boundary-only background now gives, for each \(j\le N\),
\[
 \|b_j-P_j(G_0)w_0\|_2\le C(\sqrt N h_p+N h_z),\qquad
 \|b_j-P_j(G_0)w_0\|_\infty\le C(h_p+\sqrt N h_z).
\]
For the Euclidean bound apply the column estimate \(C\sqrt{l+1}\) to the source \(\ell^1\) norm and sum in time by Cauchy-Schwarz. Its multiplier is \((\sum_{l<N}(l+1))^{1/2}\le C N\). For a single coordinate use the entry bound and multiplier \(\sqrt N\). In particular \(\|f\|=O(N^{-1/2})\), \(|e_{\rm term}^{\mathsf T} f|=O(1/N)\), and \(\|B\iota-e_{\rm term}\|=O(N^{-1/2})\).

[증명] Finite propagation and the last-column bound give \(\|B^{\mathsf T}e_{\rm term}-\iota\|=O(N^{-1/2})\), including the normalization of that last vector: its final coordinate is \(1+O(N^{-1/2})\), and all earlier coordinates are identically zero. Therefore \(\|(B^{\mathsf T}B-I)\iota\|=O(N^{-1/2})\). The Gram inverse is uniformly bounded, so \(\|B(B^{\mathsf T}B)^{-1}\iota-e_{\rm term}\|=O(N^{-1/2})\). Substitution in (1) gives \(O(1/N)\), using the bound on \(e_{\rm term}^{\mathsf T}f\) for its leading term. This argument treats complex symmetric matrices with the Euclidean error bounds also after transposing.

## Precision of the local pressure

[증명] At depth \(N\), the existing saddle proof now uses \(M=C/N\) as a bound for \(L\), on radii \(r_p\asymp1/N,\ r_z\asymp N^{-3/2}\). Its local analytic range is \(|t|\le c N^{-2}\), since \(|t|M/r_z^2\) controls the Hessian perturbation. On this range the holomorphic normalized saddle has bound \(O(r_z^2)\), including its \(Nt^2/2\) normalization. Removing the double zero in \(t\) and in the cross data from the remainder, and integrating empirical moment deviations, gives the following upper at matched populations with central overlaps \(|q|\le\epsilon_0/N\):
\[
 t N v_c^2 q^2+
 C\big(t^2 N^3+ |t|N^2(|e-e_c|+|v-v_c|+b)\big)q^2
 + C |t|N^3 q^4 .
 \tag{2}
\]
The empirical fluctuation cost \(C t^2 N^2q^2\) is included in the displayed bound and uses \(|t|N\ll1\). For example the saddle remainder costs \(C t^2 M^2 r_z^{-2}r_p^{-2}q^2=Ct^2 N^3q^2\). The fourth derivative of the population term costs \(C|t|M r_p^{-4}=C|t|N^3\). These bounds estimate the contribution in the local empirical and innovation charts. On outside histories retain the actual diagonal windows. Their conditional innovations have outside rate at least \(cN^{-3}\), and the empirical row moments have outside rate at least \(cN^{-2}\), for fixed \(N\) and \(n\to\infty\). This separation uses the original diagonal-window weight bound on those events. The entire unrestricted real moment generating function need not equal the local saddle outside its smaller identification domain.

[증명] For the single-tilt comparison take \(N=\lfloor \lambda D^{-1/2}\rfloor,\ v=V-D/N,\ a=-2(v-d)/(Nv_c)\). At \(|q|\le\epsilon_0/N\) the negative quadratic contribution has magnitude \(\asymp Dq^2\). The quadratic error in (2) is \(O(D^2 N)q^2=o(D)q^2\); the quartic error is \(O(DN^2)q^4\), absorbed into the base strict quartic by small \(\lambda\). On empirical or innovation histories outside the local charts, keep the \(N\) original windows: \(Na^2=O(D^2/N)=o(N^{-3})\), and the baseline \(D q^2=o(N^{-3})\). By taking \(h_0\) small the bad terms have strict exponential gaps. For \(\epsilon_0/N\le |q|\le q_{\rm fix}\) the direct window bound requires \(D\ll q^2\), but at the lower endpoint \(D/q^2\le C\lambda^2\) and this arbitrarily small constant is sufficient to retain a strict quartic margin. The gated additional weight \(Na^2=O(D^2/N)=o(N^{-4})\). On remaining overlaps the earlier strict comparison and Hamming count apply. The lower count loss after undo and concentration is \(O(D^2/N)\), proving the stated \(O(D^{5/2})\) estimate. All thresholds and prefactors may depend on \(e\) after its choice.

[수치만] The terminal-polynomial identity was checked on general real symmetric and complex symmetric matrices, with a rejection of its incorrect sign. The program separately tests \(P_N(G_0)w_0=0\), the exact vanishing of earlier columns at the tagged terminal site, Gram dual normalization and the trace on five finite paired frame sizes. The enlarged-perturbation control fails the original Gram tolerance. [Program](terminal.py) · [Output](terminal.log)

    python3 -B terminal.py
