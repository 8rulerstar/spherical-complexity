# Fixed-depth Lanczos constraints at the SK critical energy

[증명] Let \(D=V(e)-(2-2e)\), \(v_c=V(e_c)\), and \(K=\operatorname{Var}(h^2)-\operatorname{Cov}(h^2,h)^2/v_c\) at the critical one-body law. For each fixed positive integer \(L\), imposing windows on the \(L\) diagonal Lanczos coefficients after the spin direction gives
\[
 \limsup_{e\downarrow e_c}\frac{\Sigma(e)-\underline s(e)}{(e-e_c)^2}
 \le \frac{D'(e_c)^2}{2(K+2L v_c^2)} .                     \tag{1}
\]
Here \(\underline s\) is the local high-probability lower exponent for the unrestricted stable count. In particular its loss from the annealed rate is \(o((e-e_c)^2)\). The integer is fixed before \(n\to\infty\) and \(e\downarrow e_c\); taking the infimum of the resulting bounds uses no depth-uniform estimate. This argument uses the critical quartic sign, compact noncentral strict gap, one-body entropy Hessian and final count concentration in the cited SK draft. [Single diagonal argument](../rayleigh/PROOF.md) · [Canonical moment concentration](../krylov-concentration/PROOF.md) · [Central fourth-order comparison](../../map/center/PROOF.md)

## Adapted reveal of two Lanczos chains

[증명] Write \(v_{i,0}=u_i,\ v_{i,1}=w_i\) for replica \(i=1,2\). Normalize each successive residual so that
\[
 A v_{i,j}=\beta_{i,j}v_{i,j-1}+\alpha_{i,j}v_{i,j}
                     +\beta_{i,j+1}v_{i,j+1},
 \qquad \alpha_{i,0}=m_i,\quad\beta_{i,1}=\sqrt{v_i}.
\]
Set \(\beta_{i,0}=0\). In full GOE, for a single state conditional on its fields, the conditional law of every successive \(\alpha_{i,j}\) given preceding reveals is \(N(0,2/n)\) for \(j\ge1\). Indeed the own current unit direction is in the orthogonal complement of its predecessors. Gaussian projection onto that complement leaves an independent GOE there. This also holds for adapted directions by conditioning on successive revealed columns, since the next direction is measurable in previous columns. Norm-zero residuals at any fixed depth have probability zero for sufficiently large \(n\). Thus tilting by \(\prod_{j=1}^L\exp(na_j\alpha_{i,j}/2-na_j^2/4)\) and retaining \(|\alpha_{i,j}-a_j|<\eta\) for all \(j\) preserves a fraction tending to one of the weighted single-state mean. Undoing costs \(\sum a_j^2/4+O(\eta\sum|a_j|)\) per spin.

[증명] In the pair, at level \(j\ge1\) let \(F=[v_{1,0},\ldots,v_{1,j-1},v_{2,0},\ldots,v_{2,j-1}]\), \(B=AF,\ G=F^TF,\ P=FG^{-1}F^T,\ z_i=v_{i,j},\ r_i=(I-P)z_i\). These are exposed quantities. In a neighborhood of the decoupled population \(G\) is invertible. The conditional mean of \(A\) is \(M=AP+PA-PAP\), with residual independent GOE on \(P^\perp\). Denote \(\mu_i=z_i^TMz_i\). The normalized two-diagonal factor has conditional mass \(\exp(n H_j)\), where
\[
 H_j=\tfrac{a_j}{2}(\mu_1+\mu_2)+\tfrac{a_j^2}{4}
       \left[\sum_{i,h}(r_i^Tr_h)^2-2\right].              \tag{2}
\]
Under the normalized tilted transition, the next revealed columns \(Az_i\) have conditional means
\[
 b_i=Mz_i+a_j\sum_h r_h(r_h^Tr_i)
\]
and centered noise \(P^\perp W P^\perp r_i\) with \(W\) full GOE of scale \(1/n\). Completing the square in the compressed GOE gives this identity, including the effect of each replica on the other. Conditional on the revealed columns, the conditional law of the subsequent compression is unchanged. Thus the original weighted expectation can be computed by sequential normalized transitions, multiplying \(\exp(nH_j)\) on the way. Conditioning on an a priori fixed future sequence of directions would not yield this transition.

[증명] For a fixed depth all steps can be expressed with a finite Gram record consisting of the vectors in \(F,B,z_1,z_2\). The limiting conditional moment map takes
\[
  \langle h,Az_i\rangle=\langle h,b_i\rangle,\qquad
  \langle Az_i,Az_{i'}\rangle=\langle b_i,b_{i'}\rangle+
                                          \langle r_i,r_{i'}\rangle          \tag{3}
\]
for all exposed vectors \(h\), and obtains the next directions by the Lanczos subtraction and normalization. All dot products involving \(M\) use the finite Grams and \(G^{-1}\). This map is real analytic locally where \(G\) has smallest eigenvalue bounded below and the two outgoing norms are bounded below. In particular on the zero-overlap starting population, both replicas have orthogonal histories of norm one, \(\alpha_{i,j}=a_j\), \(\beta_{i,j+1}=1\) for \(j\ge1\). These identities follow immediately from (3), since \(P z_i=0\), \(Mz_i=\beta_{i,j}v_{i,j-1}\) and \(r_1^Tr_2=0\). Induction thus gives a common neighborhood for each fixed \(L\).

[증명] The actual Gram update has a conditional \(C_L\exp(-c_Lnt^2)\) tail about (3), for \(0\le t\le t_0\), on a sufficiently small compact neighborhood of the deterministic history and fixed \(t_0\). To check it, split \(P^\perp\) into the span of the projections of the finite list of exposed vectors and its orthogonal complement. Coordinates of the noise projected on the finite span are Gaussian with variances \(O_L(1/n)\). In its complement the row pairs of coordinates of the two noises are independent centered Gaussians of covariance \((\langle r_i,r_{i'}\rangle)_{ii'}/n\). This follows from the GOE covariance applied to two complement basis vectors and the deterministic \(r_i\). Therefore the centered Gram deviations in the complement obey the scalar Gaussian square-moment Chernoff bound, also for mixed products by polarization. Their conditional expected Gram is \((1-O_L(1/n))(\langle r_i,r_{i'}\rangle)\). The finite projected noise and its squares have the same stated deviation estimate up to constants (on bounded \(t\)); the conditional means and their coefficients are bounded on the compact. There are finitely many entries. The \(O_L(1/n)\) centering error is absorbed by increasing \(C_L\). Continuity and uniform Lipschitz bounds of the coordinate changes give the same tail locally for the normalized updated record. The starting record depends smoothly on the ten concentrated block moments and \(q\), with positive individual variances at the population. Iteration of these finite conditional tail bounds, or a union bound with successively reduced thresholds using the finite Lipschitz constants, gives the same tail on histories up to their exit from a small fixed neighborhood. The exit probability is \(O_L(e^{-c_Ln})\). [Starting moment estimate](../krylov-concentration/PROOF.md)

## Critical overlap propagation at zero tilt

[증명] In this section the population is exactly critical and all \(a_j=0\). Put \(v=v_c,\ m=2-v,\ t_0=1,\ t_k=\sqrt v\) for all \(k\ge1\). In this section \(t_k\) denotes a coordinate, unrelated to a deviation cutoff. At zero overlap the common own Jacobi matrix \(J\) has diagonal \(m,0,0,\ldots\) and positive off-diagonal entries \(\beta_1=\sqrt v,\ \beta_k=1\ (k\ge2)\). It satisfies \(Jt=2t\) entrywise, and \(\beta_k t_{k-1}=t_k\) for \(k\ge1\). All own coefficients are even in signed overlap \(q\), by changing the sign of replica two and using Gaussian symmetry. Cross overlaps are odd under the same operation. From the starting Gaussian pair calculation,
\[
 [q]\langle v_{1,i},v_{2,j}\rangle=t_i t_j\qquad (i,j\le1).
\]
In fact the critical shift slope is \(v/2\), giving \([q]\langle w_1,u_2\rangle=\sqrt v\); the signed block covariance slope \(v^2\) gives \([q]\langle w_1,w_2\rangle=v\). [Starting derivatives](../rayleigh/PROOF.md)

[증명] The same cross-overlap formula holds for all fixed \(i,j\). Assume it through \(k\ge1\). For \(b<k\), move \(A\) in \(\langle A v_{1,k},v_{2,b}\rangle\) to the other side and use the own three-term recurrences. The coefficient for \(\langle v_{1,k+1},v_{2,b}\rangle\) times \(\beta_{k+1}\) is \(t_k(Jt)_b-\beta_k t_{k-1}t_b\), since \(\alpha_k=0\). This equals \(t_k t_b\). For \(b=k\), the conditional mixed mean \(\langle v_{2,k},Mv_{1,k}\rangle\) has linear coefficient \(2\beta_k t_{k-1}t_k\). Indeed the projections of each current vector on the other history are \(q t_k(t_0,\ldots,t_{k-1})+O(q^2)\) in inner-product coordinates, the own past projection vanishes, and the opposite factor from \(B^T v_{i,k}\) on its own history is \(\beta_k e_{k-1}\). The \(PAP\) term is quadratic or smaller. Subtracting the known predecessor therefore gives \([q]\langle v_{1,k+1},v_{2,k}\rangle=\beta_k t_{k-1}t_k=t_k^2\). For the two outgoing directions, the deterministic parts of both residuals after Lanczos subtraction vanish at \(q=0\) and have norm \(O(|q|)\). This follows directly from \(M=AP+PA-PAP\), \(Pz_i=O(q)\), and \(PAz_i=\beta_k v_{i,k-1}+O(q)\) in norm. Their mutual product is \(O(q^2)\). The noise product in (3) contributes \(\langle r_1,r_2\rangle=\langle z_1,z_2\rangle+O(q^2)\); the normalizing outgoing norms equal one at \(q=0\) and are even. This proves the induction, including the diagonal. In particular the second-step directions \(s_i=v_{i,2}\) have linear overlap coefficients \(\sqrt v\) against the other spin and \(v\) against the other \(w\) and \(s\).

[증명] For the conditional mean \(\mu_i\) at any fixed \(k\ge1\) write \(\tau=(t_0,\ldots,t_{k-1})^T,\ N=\|\tau\|^2,\ z=v_{1,k}\). Its components \(S=F^Tz\) on its own/other history are \(0,q t_k\tau+O(q^3)\). The cross block of \(G\) is \(q\tau\tau^T+O(q^3)\). The components of \(B^Tz\) are \(\beta_k e_{k-1}+O(q^2),2q t_k\tau+O(q^3)\) by self-adjointness and \(Jt=2t\). At zero the diagonal blocks of \(F^TB\) are \(J_{<k}\), the truncated own Jacobi matrix. Insert these into
\[
 \mu_i=2 S^T G^{-1}B^Tz-S^TG^{-1}(F^TB)G^{-1}S.
\]
Using \(\tau^T J_{<k}\tau=2N-\beta_k t_{k-1}t_k\), its \(q^2\) coefficient is
\[
 t_k^2\{(2-2\beta_k t_{k-1}/t_k)N+\beta_k t_{k-1}t_k\}
 =t_k^4=v_c^2.                                             \tag{4}
\]
Thus the linear response to a gate on each diagonal is independent of its level at criticality.

## The radial response before adding a radial weight

[증명] At every \(k\ge1\) the deterministic value of \(\beta_{i,k+1}^2\) under the untilted pair has expansion \(1+v_c^2 q^2+O_k(q^4)\). To see this directly for replica one, let \(P_o\) project on its own directions through \(k\), and set \(z=v_{1,k}\). Formula (3) gives
\[
 \beta_{1,k+1}^2=\|(I-P_o)Mz\|^2+\|r_1\|^2
\]
in the deterministic map. Its conditional noise projections on any fixed finite list of directions vanish in that map. The second summand is \(1-q^2t_k^2N+O(q^4)\). For the other term write \(Mz=(I-P)APz+PAz\). In the moving, almost orthogonal pair of own frames,
\[
 \begin{aligned}
 (I-P)APz &= q t_k\beta_k t_{k-1}v_{2,k}+O(q^2),\\
 PAz &= \beta_k v_{1,k-1}
          +q(2t_k-\beta_k t_{k-1})\sum_{b<k}t_b v_{2,b}+O(q^2).
 \end{aligned}
\]
The remainders here are in Euclidean norm, by boundedness of all finite Gram inverses and of the exposed images. The own \(\beta_k\) in the displayed linear expansion denotes its critical value; its variation is \(O(q^2)\). Projecting off the own history changes the order-\(q\) other-replica terms by \(O(q^2)\). Thus the squared residual of \(Mz\) has \(q^2\) coefficient \(t_k^2(N+t_k^2)\), giving the claim after adding the noise part. In the single-state law \(\beta_{i,k+1}^2\) has distribution \(\chi^2_{n-k-1}/n\) conditional on the previous own reveals. This radial coefficient describes the derivative of a radial exponential tilt at tilt parameter zero. The proof of (1) uses diagonal gates alone.

## Transfer of the linear response to the count

[증명] For parameters close to criticality let \(T_j^*(q,a)\) denote the successive deterministic histories of (3), starting at the population for the \(q\)-dependent scalar and quadratic field dual. In particular later histories already include the tilt of earlier steps. Put \(A_*=\sum_{j=1}^L |a_j|\). Each \(H_j\) is analytic locally on the admissible Gram coordinates, which enforce exact own orthogonality. At a decoupled history \(Pz_i=0\). The value and all admissible history derivatives of \(H_j\) vanish there. To see the latter directly, \(F^Tz_i\) is identically zero on the own past coordinates; the potentially linear other components multiply \((AF)^Tz_i\) on the other history, zero at decoupling, or an off-diagonal block of \(G^{-1}\), also zero there. All other terms of \(\mu_i\) already have two factors of \(F^T z_i\). The diagonal variances \((r_i^Tr_i)^2-1\) are quadratic in the projections, and the cross variance is a square. These identities persist at \(q=0\) for all sufficiently small tilts and changes of the one-state parameters, since the maps in (3) preserve decoupling there. Analyticity, evenness under replica spin sign reversal, and (4) therefore give at the population histories
\[
 \sum_{j\le L} H_j
 =v_c^2 q^2\sum_{j\le L}a_j
  +O_L\big([A_*^2+A_*(|e-e_c|+|v-v_c|+b)]q^2+A_*q^4\big) .              \tag{5}
\]
Here the field duals have \(O(q^2)\) increments from their calibrated one-body values. On the finite history neighborhood, replacing the populations by random histories changes the left side by at most \(C_L A_*(|q|T+T^2)\), where \(T\) is the maximum of the deviations of all histories. The derivative bound follows by smoothness from its vanishing at the decoupled histories.

[증명] Under the sequence of normalized transition kernels the estimate on \(T\) from (3) integrates this last error to a bounded factor times \(\exp(n C_L A_*^2 q^2)\), for small enough \(A_*\). Indeed absorb \(C_L A_* T^2\) into a quarter of the Gaussian tail exponent and bound the linear term by another quarter plus \(C'_L A_*^2 q^2\). The initial canonical bridge and all conditional normalization factors have been included. The pair law outside the local histories is handled by stopping at its earliest exit. Until that transition all \(H_j\) are bounded in absolute value by \(C_L A_*\) on the neighborhood. Under the normalized kernels the probability of the exit is \(O_L(e^{-c_L n})\), by the finite-step estimate (including an exit already at the starting field moments). For the remaining, unnormalized transitions the *original* factors on all remaining imposed windows satisfy
\[
 \prod_{j\ {\rm remaining},\,i=1,2}
      \exp(na_j\alpha_{i,j}/2-na_j^2/4)
 \le\exp[n\textstyle\sum_j(a_j^2/2+|a_j|\eta)].
\]
The exit contribution is therefore exponentially negligible when \(A_*,\eta\) are small. No bound on an inverse Gram matrix outside the good neighborhood is used. This localization also justifies dropping the narrow diagonal windows on the good histories for the upper bound. The original field gates are retained where needed for changing the \(q\)-dependent scalar tilt and can then be dropped in bounding the central canonical expectation. The binomial prefactor remains \(O(n^{-1/2})\).

[증명] The central base excess is bounded above by \(T_2 q^2-c_0q^4+O(\eta q^2)\), uniformly near the criticality in a fixed overlap neighborhood, where \(T_2=v(2-v+2e)(2e+v-2)/(2(2-v))\). Adding (5) and the concentration error gives a strictly negative curvature with the choice below. For compact overlaps outside that neighborhood the original strict critical gap persists; the total diagonal factor on its imposed windows has exponent at most \(\sum_j(a_j^2/2+|a_j|\eta)\), arbitrarily small. On the terminal Hamming range the raw field and diagonal conditions cost the single-state exponential rate, which remains positive, while every admitted tilt varies within \(\exp[O_L(n\eta)]\) of its target value. The bounded second-moment ratio and positive-probability raw count follow by the same overlap summation as for one diagonal. Dropping all auxiliary gates retains a positive margin \(b\) in the energy window. The independent GOE diagonal only changes fields by \(o_{\mathbb P}(1)\) uniformly, and the energy-and-margin order-statistic concentration then raises the count to high probability for the hollow model. [Pair comparison and amplification](../rayleigh/PROOF.md) · [Finite-window concentration](../../lower/continuation.md)

[증명] Fix \(L\) and take \(x=2L v_c^2/(K+2L v_c^2)\). Choose \(v=2-2e+xD\) and \(a_j=-xD/(Lv_c)-D^{3/2}/L\) for every \(j\). At zero margin \(v<V(e)\), so the one-body canonical quadratic tilt is negative. The central coefficient for each fixed \(L\) is
\[
 v_c xD+v_c^2\sum a_j+O_L(D^2)
      =-v_c^2D^{3/2}+O_L(D^2)<0
\]
for sufficiently small \(D>0\). The quartic remainder stays negative in a fixed neighborhood by taking \(D\) small. Choose \(b,\eta>0\) successively small to preserve all strict comparisons. Undo the weights and let the widths and then the auxiliary margin approach zero at each fixed energy. In units of \(D^2\) the leading raw-rate loss is
\[
 \frac{(1-x)^2}{2K}+\frac{x^2}{4L v_c^2}
       =\frac{1}{2(K+2L v_c^2)} .
\]
This proves (1). The annealed upper bound implies \(\Sigma(e)-\underline s(e)\ge0\). Sending \(L\) to infinity in (1) proves the little-\(o\) assertion, without controlling the behavior for any explicit diverging depth \(L(e)\). This does not identify the next scale of the loss or its coefficient. Diagonal gates suffice for this conclusion. No radial-tilt conclusion is needed.

[수치만] The companion check constructs the two Lanczos chains as ordinary Euclidean vectors, forms the full conditional GOE mean, and propagates the two outgoing noise directions in a fresh two-dimensional space via their covariance at every step. It compares the finite-difference cross overlaps and diagonal means with the formulas above through eight steps, at two critical parameter pairs with rational \(\sqrt v\). Both a halved step-size check and a genuinely noncritical parameter control are included. Run \(\texttt{python -B euclidean.py}\) in this directory.
