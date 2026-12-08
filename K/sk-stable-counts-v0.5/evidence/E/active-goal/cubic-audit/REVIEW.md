# Audit of the cubic bound with two overlap-dependent Lanczos tests

[증명] I obtain
\[
 \Sigma(e)-\underline s(e)\le C D^3,\qquad
 D=V(e)-(2-2e)>0
\]
for sufficiently small \(D\), from the complex projection estimate stated below and the SK draft's critical compact-overlap, fourth-order and count-concentration estimates. \(C\) is not an asymptotic coefficient. The norm estimates, change of tilt and order of choices are detailed here so that the implications can be checked independently.

## Terminal projection estimate

[증명] Let \(k\) be a positive integer, \(G\) the tagged compressed block matrix, \(w\) its initial residual and \(B_j=P_j(G)w\), where \(P_0=1,P_1=x,P_{j+1}=xP_j-P_{j-1}\). Let \(B=[B_0,\ldots,B_{k-1}]\), \(P=B(B^TB)^{-1}B^T\), and \(b=B(B^TB)^{-1}e_k\) with one-based coordinate \(e_k\). Bilinear transposes are used for holomorphic quantities. Since \(G B_j=B_{j+1}+B_{j-1}\), collecting diagonal elements in the column coordinates gives
\[
 \operatorname{tr}(PG)=b^TB_k .
\]
Indeed all columns of the coordinate matrix \((B^TB)^{-1}B^T G B\), except the last, are shifts with zero diagonal. In the last column \(B_{k-2}\) also has zero last coordinate. In the real problem the trace is the signed sum of the tagged scalar Lanczos diagonals. The estimate controls the absolute value of that sum. A common tilt on the chosen prefix needs precisely this estimate. The formula remains true on the complex domain by the same algebra (and also for \(k=1\), with \(B_{-1}=0\)).

[증명] Work on Euclidean complex balls \(h_p\le c/k,\ h_z\le c/k^{3/2}\) about the marked critical reference. The background argument in the anisotropic note gives \(\|B-B^0\|_{\rm HS}<1/50\). The final two columns have a stronger individual estimate
\[
 \|B_k\|+\|B_{k-1}-E\|\le C/\sqrt{k},
\]
where \(E=B^0_{k-1}\) is the marked free terminal unit vector and \(B_k^0=0\). To check it, compare the background \(G_b(p,z_0)\) to the reference \(G_0\). At time \(h\le k\) the initial-vector error contributes \(C\sqrt k\, h_p\) using the uniform column bound for \(P_h(G_0)\) and the bounded support of the error. The boundary Duhamel terms contribute \(C\sqrt k\,h_p\sum_{j<k}\|\Pi P_j(G_b)w\|\le C\sqrt k\,h_p\), using the time-\(\ell^1\) estimate for the boundary input. Next write \(H=G-G_b\). Its columns have bounded support size and \(\|H\|_{\rm HS}\le C h_z\). For each time \(l\) and vector \(u\),
\(\|P_l(G_b)H u\|\) can be bounded using the coordinate-column estimates and the sparsity of \(H\). In the individual terminal-column Duhamel sum a useful rigorous bound is
\[
 \sum_{j<k}\|P_{k-1-j}(G_b)H B_j\|
 \le C\sqrt{k}\sum_{j<k}\|H B_j\|_1.
\]
The right side needs a time-\(\ell^1\) estimate; bounding it naively just by \(\|H\|_{\rm HS}\|B\|_{\rm op}\) can lose \(\sqrt k\). A sharper grouped estimate is supplied in the next paragraph. [Reference polynomial column and time estimates](../depth-uniform/ANISOTROPIC.md)

[증명] Write \(B_j=B_j^b+(B_j-B_j^b)\), or more directly \(B=B^0+E_B\). The term with the reference columns has
\[
 \sum_j\|P_{k-1-j}(G_b)H B_j^0\|
 \le C\sum_j\sqrt{k-j}\,\|H e_{s_j}\|_2
 \le C k\|H\|_{\rm HS},
\]
because \(B_j^0\) are distinct coordinate vectors and each column of \(H\) is sparse. For the remainder, write the column \(H E_{B,j}\) as a sum of columns indexed by \(i\); each propagated column has norm at most \(C\sqrt{k-j}\|He_i\|\). Cauchy-Schwarz in \(i\), then in \(j\), gives
\[
 \sum_j\left\|P_{k-1-j}(G_b)H E_{B,j}\right\|
 \le C\|H\|_{\rm HS}
      \sum_j\sqrt{k-j}\,\|E_{B,j}\|_2
 \le Ck\|H\|_{\rm HS}\|E_B\|_{\rm HS}.
\]
This proves the claimed order \(k h_z=O(k^{-1/2})\) without any sparsity hypothesis on the propagated residuals. The same estimates hold at time \(k-1\).

[증명] Finite propagation implies \(B_j^TE=0\) for \(j<k-1\); the starting support is in the incoming two-dimensional level or the prior spin block. Thus \(\|B^TE-e_k\|=O(k^{-1/2})\). Since \(\|(I-P)E\|\le C\|E-B_{k-1}\|\), the bounded Gram inverse shows \(\|b-E\|=O(k^{-1/2})\). Furthermore \(|E^TB_k|\le C/k\). For this last bound use path length. All lower monomials of \(P_k\) have length at most \(k-2\) and cannot reach the terminal level. From the initial innovation level, a length-\(k\) path to level \(k-1\) has exactly \(k-1\) forward steps and one within-level step. Every product of forward blocks is bounded by \(\prod_i(1+\|\Delta R_i\|)\le\exp(C\sqrt k h_z)\) (a bounded initial chart factor can also be included). The within-level insertion costs at most \(C(h_p+\sum_j\|\Delta B_j\|)\le C(h_p+\sqrt k h_z)\), since the reference within-level diagonals of the propagating chains vanish. Beginning instead in the prior spin block contributes \(O(h_p)\): the tagged starting residual has only this much projection there, and all \(k\) steps must now be forward. There is no path that can go backwards and still arrive. The tagged projection \(I-u u^T\) modifies only the initial spin block and its adjacent links and preserves the level structure. The same estimates apply with the tags interchanged. Consequently \(|b^TB_k|\le |E^TB_k|+\|b-E\|\|B_k\|\le C/k\) on the required complex domain.

## Uniform local expansion and remote events

[증명] Let \(k\) be the prefix depth, \(t\) the common prefix tilt and \(I(z)\) the independent Gaussian/chi innovation rate. From the bound \(\sup|L|\le C/k\) just proved, the conditional local saddle equation \(\nabla I=t\nabla L\) is a contraction for \(|t|\le c/k^2\), with displacement \(O(|t|\sqrt k)\) inside the innovation ball of radius \(c k^{-3/2}\). Its value \(\Psi=tL(p,z_*)-I(z_*)-k t^2/2\) has sup norm \(O(k^{-3})\) on that tilt disk, and \(O(|t|/k)\) on a reduced disk. The diagonal block saddle at zero mixed coordinates cancels its normalization exactly: there are \(2k\) real diagonal innovations, each tilted from \(N(0,2/n)\) to mean \(t\). Positive chi degrees perturb only finite-\(n\) prefactors at each fixed \(k\). Reflection and the critical slope yield, on the reduced row/overlap neighborhood and for \(b,D\) sufficiently small,
\[
 \Psi_{\rm pair}
 \le t k v_c^2 q^2+
 C\big\{|t| k^2(D+b)+t^2 k^3+t^2 k^2\big\}q^2
 +C|t|k^3q^4 .                                             \tag{2}
\]
To see the powers, remove the double zero in \(t\) and in the cross variables from the normalized analytic remainder. Its norm \(O(k^{-3})\) is divided by \((k^{-2})^2(k^{-1})^2\), producing \(k^3\). For \(L(p,z_0)\), Cauchy for the \(q^2\) coefficient and one parameter derivative costs \(O(k^2)\), while its fourth-order remainder costs \(O(k^3)\). The empirical canonical row fluctuation \(T\) adds \(C|t|k(|q|T+T^2)\) before integration and \(Ct^2 k^2 q^2\) afterwards. Constants are dimension-independent for these fixed-order directional Cauchy estimates on Euclidean balls, by polarization. The local innovation integral has prefactor bounded by a constant depending on \(k\) and the fixed energy since its strongly negative Hessian integrates against the \(n^{\dim z/2}\) prefactor. Apply (2) only on the local innovation ball. [Exact frame and decoupling](../krylov-frame/PROOF.md) · [Uniform empirical-moment tails](../krylov-concentration/PROOF.md) · [Calibrated diagonal response](../krylov-chain/PROOF.md)

[증명] The relevant pair count has **all original diagonal windows** \(|d_{i,j}-a|\le h\). Partition the central/middle expectation into remote empirical rows, remote prefix innovations with local rows, and the local integral. For either remote event keep the original weights and all windows before any tilt change. Their deterministic extra factor is at most \(\exp[n(Na^2/2+N|a|h)]\). On the baseline canonical pair measure the row tail at distance \(c'/k\) has cost \(c_1/k^2\) when the population lies deeper inside the local ball. Conditional on a fixed pair of fields, the normalized innovation variables of the prefix are independent of those fields and have remote cost \(c_2/k^3\); reduce \(c_2\) if necessary for fixed-dimensional density prefactors. Thus the remote upper is bounded by the original base exponent plus \(Na^2/2+N|a|h-c_3/k^3\). It need not be obtained from an ungated saddle integral over all innovations. In particular a claimed comparison of the **ungated** remote integral using only a spectral norm bound at the present tilt scale would not suffice.

[증명] On the local event, keep the original windows long enough to replace the normalized weights by the \(k\)-prefix weights at \(t\), dropping the remaining weights. For both replicas the logarithmic cost per spin is at most
\[
 \tfrac12 k(a-t)^2+\tfrac12(N-k)a^2+
       h[k|a-t|+(N-k)|a|].
\]
The completing-square identity follows separately on each \(d_{i,j}\) centered at the **original** \(a\). When \(a,t<0\), the non-width cost is at most \(Na^2/2+k t^2/2\). The possibly extremely narrow \(h\) is fixed after the energy has been fixed. In the center take \(t=a,k=N\) so that there is **zero cost and zero window error** from this replacement. Near zero the scalar field-tilt change has error \(O(hq^2)\); an overlap-independent width error there would invalidate the bounded prefactor. In the middle \(|q|\ge\theta/N>0\), all remaining width errors may be dominated by a fixed fraction of the smallest strict slack on that compact interval.

## Joining the regimes

[증명] Take \(N=\lfloor\lambda/D\rfloor,\ \delta=v-(2-2e)=D(1-1/N)\), and \(a=-2\delta/(Nv_c)\). All limits in \(n\) are taken after \(D,N\) are fixed. With \(0<|q|\le\theta/N\) use the \(N\)-prefix at \(a\). The base quadratic is \(v_c\delta+O(D^2)\), so adding \(aNv_c^2\) leaves \(-v_c\delta+O(D^2)\). Equation (2) has quadratic errors \(O(D^2 N+D^2)\), and its quartic error divided by \(Dq^2\) is \(O(N^2q^2)\). Choose \(\theta\) small and then \(DN\le\lambda\) small enough. Retain the base strictly negative quartic or discard it after checking its sign. The remote exponents are also small enough: \(N^3(Na^2)=O(\lambda^2)\) and \(N^3Dq^2\le\lambda\theta^2\). Thus upper-bounding remote probabilities by \(C_{D}e^{-n c/N^3}\) relative to the base gives a strictly negative rate uniformly even at \(q=0\).

[증명] Choose \(0<\epsilon<\theta/2\) and on \(\theta/N\le|q|\le\epsilon/2\) use \(k=\lfloor\epsilon/|q|\rfloor,\ t=-\alpha q^2\). Then \(2\le k\le N,\ \epsilon/2\le k|q|\le\epsilon,\ kD\le\epsilon\lambda/\theta\), and \(|t|k^2\le\alpha\epsilon^2\). After adding the original positive base term \(C Dq^2\), an upper bound on the list of positive errors, divided by \(|t|k q^2=\alpha k q^4\), is a constant times
\[
 \frac{\lambda}{\alpha\epsilon\theta}
 +\frac{\epsilon\lambda}{\theta}
 +\alpha\epsilon^2+\epsilon^2+\alpha
 +\frac{\lambda^2}{\alpha\epsilon\theta^3},
\]
apart from width and \(b\) errors that vanish at fixed \(D\). The terms correspond respectively to the base term, parameter drift, saddle/empirical errors, quartic error, \(kt^2\), and \(Na^2\). Choose \(\theta\) sufficiently small for the center and the complex disks, \(\epsilon\) smaller for the reduced disks and the quartic remainder, \(\alpha>0\) small, and \(\lambda>0\) last. The sum can be made less than \(v_c^2/2\). This gives a negative middle rate of order \(-c\alpha\epsilon |q|^3\), and the endpoint \(q=\theta/N\) belongs to both ranges. For the remote bound, multiplying by \(k^3\) gives \(Dq^2k^3\le Dk\epsilon^2\le\epsilon^3\lambda/\theta\), \(Na^2 k^3\le C(DN)^2\), both arbitrarily small. The floor of \(\epsilon/|q|\) therefore causes no uncovered overlap.

[증명] Above \(\epsilon/2\), use the critical compact-overlap gap on each fixed compact separated from the endpoints and Hamming counting sufficiently near the endpoints. The critical Hamming radius can be fixed since the one-body rate stays positive. Their width errors and \(Na^2=O(D^3/\lambda)\) vanish. Take the row margin positive only after preserving the strict choices: at fixed \(D\), \(v=V-D/N<V\) permits sufficiently small \(b>0\) with the row quadratic tilt negative. One can then make \(h\) as small as all the comparisons require and take \(n\to\infty\). Superconcentration is applied only to the original margin and energy after dropping the auxiliary constraints, and the GOE diagonal is then negligible. The expected rate becomes the desired high-probability lower after these limits. For the pair sum there are at most \(N\) prefix depths, all fixed at the selected energy. The \(O_D(1)n^{-1/2}\) prefactor near zero sums against \(e^{-c nDq^2}\); all the other regimes retain a strict exponential gap for fixed \(D\). The single-state loss is \(O(D^2/N^2+Na^2)=O(D^3/\lambda)\) and \(\lambda\) here is a fixed positive constant. Neither an explicit numerical \(D_0\) nor an asymptotic constant follows from this audit.

[증명] The optional rational replay enumerates all corners of the two-replica diagonal windows in 60 instances. Their linear exponents attain the stated bound exactly in all 60. Replacing its quadratic constant by (7/16) fails for 54 instances, retaining equality only on the six zero-cost cases. Run `python3 -B window_check.py` from this folder. [Exact corner check](window_check.py)
