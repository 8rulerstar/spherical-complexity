# Quartic coefficient at a simple upper-edge contact

[증명] In the shrinking-window local pair problem of [PROOF.md](PROOF.md), take the entropy-minimizing prefix with the resonant last cell. Let \(d=2-m,\ s=v/d-1\), and assume positive \(s\), \(m>0\), and a strict lower spectral edge as in that note. The profiled pair excess is \(P_L q^4+O_L(q^6)\), with
\[
 P_L=P_\infty-k A^3-A^4/4,\qquad
 k=1+\frac{dL}{1+Ls},\quad A=\frac{d}{(1+(L-1)s)(1+Ls)}.
\]
The symbol \(P_\infty\) denotes an explicit quartic scalar computed below. Taking large depth requires a separate limit in the remainder. In particular, a positive \(P_L\) at a specified finite depth implies a positive true pair excess for all sufficiently small nonzero overlaps at that depth.

## Row-orientation contribution

[증명] The optimizing cross moment vector has derivative \(W'_k(0)=2^k\) at contact. By the negative fixed-overlap moment Hessian and sign symmetry, replacing the optimal path by \(W_k=2^k q\) leaves its value unchanged through order four. In particular the signed centered block mean of the two positive fields is \(2dq\) and their signed centered product is \(d^2q\). Given these cross moments, the angular row-law cost has an independent expression. For a one-coordinate law \(\nu\), let \(I_\nu(q)\) denote the minimum relative entropy of the block laws versus \(\nu^{\otimes2}\), averaged with weights \((1\pm q)/2\), under these signed constraints and the fixed pooled means and variances. Let \(G=N(m,v)\) and \(T\) be the truncated Gaussian tilt with those moments on the allowed half-line. For each feasible law the total per-site row entropy is \(2H(\nu)\) minus its relative entropy, because \(\log\nu\) is quadratic on its support and the pooled moments are fixed. Conditional on the Gram data the centered vector columns are uniformly distributed on an orthogonal frame in the complement of the two spins. A Gaussian Lebesgue reference for this frame shows that the angular exponent is the row entropy restricted to allowed fields minus the unrestricted row entropy. The Jacobian of fixing the frame Gram cancels between the two probabilities. The local row variational changes are consequently \(-I_T(q)+I_G(q)\), in addition to \(H((1+q)/2)-\log 2\) for the spin count. This also follows by subtracting the two fixed-\(c,j\) Gaussian row-density expansions of [the coordinate calculation](../krylov-audit/PROOF.md). Exchange-symmetrization in the two row fields preserves the constraints and raises entropy. Both blockwise mean differences vanish since the common cross-block bond sum and equal energies impose respectively their equal weighted values and their zero pooled sum. The exponential tilt therefore covers the optimizing row laws for this local branch.

For specificity take two independent centered variables \(x,y\) of variance \(v\) under the single-coordinate law. Set
\[
 X=(x+y,\ x^2+y^2-2v),\quad H=(d/v)(x+y)+(d^2/v^2)xy,\quad
 V=E[XX^t],\quad l=E[XH]+E[XH^2]/2.
\]
Here the mean of \(X\) is zero, \(V\) is positive definite, and all required quantities involve at most the fourth centered marginal moments. The coefficient of \(q^4\) in \(I_\nu\) is
\[
 I_{\nu,4}=\frac12l^tV^{-1}l-\frac16E[H^3]
             -\frac1{24}\{E[H^4]-3E[H^2]^2\}.
\]
Indeed the signed statistics are \(Y=(x+y,xy)\) with covariance \(\mathrm{diag}(2v,v^2)\). The signed multiplier to leading order is \(q(d/v,d^2/v^2)\). The unsigned multiplier is \(q^2 u\). Expand the two block log generating functions with arguments \(q^2 u^tX\pm q H\) and weights \((1\pm q)/2\). Their fourth coefficient is \(u^tVu/2+u^tl+EH^3/6+\operatorname{cum}_4(H)/24\). The third-order correction in the signed multiplier cancels in the Legendre transform by its leading stationarity equation. Optimizing the negative of the remaining expression in \(u\) proves the formula. Smoothness follows from finite exponential moments in a neighborhood of the zero multipliers. Both the reference Gaussian and truncated Gaussian satisfy this hypothesis. Thus the angular exponent including spin entropy has quartic coefficient \(-1/12+I_{G,4}-I_{T,4}\).

## Gaussian moment cost along the edge direction

[증명] In the normalized sum and difference channels with \(\lambda=\pm q\), replace the single moment sequence by
\[
 h_i(\lambda)=(m_i+\lambda 2^i)/(1+\lambda).
\]
Finite positivity of the moment Gram matrices persists for small \(|q|\). Signed measure notation in the algebra for a negative \(\lambda\) is used only for those finite moments. Directly from the root moments,
\[
 m'=m+d\lambda/(1+\lambda),\quad d'=d/(1+\lambda),\quad
 v'=v[1+(1+d^2/v)\lambda]/(1+\lambda)^2,\quad
 s'=s+d\lambda/(1+\lambda).
\]
The infinite equality path has Chebyshev generating function \([1-(1-s)z]/[(1-z)^2(1-rz)]\) with \(r=m-1-s\). The atom at 2 has generating function \((1-z)^{-2}\), so the above update preserves the same generating-function form with \(s'\) and unchanged \(r\). The finite and infinite prefixes have the same moments through degree \(2L\); they still agree through that degree after the update. The updated finite history thus has the equality prefix through the link to site \(L\).

For the last cell, take monic polynomials \(p_j\) with squared norms \(h_j\), orthonormal values \(\phi_j=p_j(2)/\sqrt{h_j}\), and \(K_j=\sum_{i=0}^j\phi_i^2\). Under addition of mass \(\lambda\) at 2, the monic polynomial becomes
\[
 p'_j(x)=p_j(x)-\frac{\lambda p_j(2)}{1+\lambda K_{j-1}}
          \sum_{i=0}^{j-1}p_i(x)p_i(2)/h_i.
\]
Orthogonality follows by integrating against lower-degree polynomials. Its squared norm after normalization by \(1+\lambda\) is \(h_j(1+\lambda K_j)/[(1+\lambda K_{j-1})(1+\lambda)]\). Norm ratios give the change in \(b_j\), and the changes of the subleading monic coefficients give the change in \(a_j\). At the resonant terminal site, \(K_L=k,\ \phi_L^2=\phi_{L+1}^2=A,\ K_{L\pm1}=k\pm A\), by the edge pivot recurrence. The preceding adjacent-polynomial product \(p_{L-1}(2)p_L(2)/h_{L-1}\) equals \(A(1+r_L)\). These identities give, with \(t=A\lambda/(1+k\lambda)\),
\[
 b'_L=1-t^2,\qquad a'_L=t-r'_L,\qquad
 1+r'_L=(1+r_L)/(1-t),\quad r'_L=s'/(1+(L-1)s').
\]

Let \(C_0(m,v)=m^2/4+(v-1-\log v)/2\) and \(f(s)=[\log(1+s)-s+s^2/2]/2\). The updated equality prefix has cost through the prior cell \(C_0(m',v')+f(s')-f(r'_L)\) by the telescoping cell identity. Adding the terminal cost gives
\[
 C_L(\lambda)=C_0(m',v')+f(s')
 +\frac{r_L-\log(1+r_L)}2
 +\frac{t-t^2/2-\log(1+t)}2.
\]
For the algebra use \(1+r'_L=(1+r_L)/(1-t)\). Also
\[
 C_0(m',v')+f(s')=
 (m'^2+s'^2)/4+(d'-1)(s'+1)/2-\log d'/2.
\]
Substituting the displayed rational formulas for \(m',d',s'\), their polynomial part is constant: the terms in \(d\lambda/(1+\lambda)\) cancel using \(m+d=2\). Thus summing the two channels and subtracting their product cost contributes exactly \(\log(1-q^2)/2\) from these terms. The remaining terminal term has pair quartic coefficient \(kA^3+A^4/4\) by Taylor expansion. The count subtracts the Gaussian cost, which gives the stated formula with
\[
 P_\infty=\tfrac16+I_{G,4}-I_{T,4}.
\]
No spectral-density differentiation at a moving exterior eigenvalue is used.

## Consequence near the critical energy

[구간산술 인증] At \(e_c\), take \(m=2e_c\) and \(v=d=2-m\). The unrestricted Gaussian SK one-state tilt is a normal of variance parameter one truncated at zero. With Mills ratio \(h=\varphi(z)/\Phi(z)\), \(m=z+h\), \(v=1-hm\). Bracket the critical root \(m+v-2=0\) in \((1.08,2)\). Its local derivative is positive by \(m'=v>0\) and \(v'=h(m^2-v)>0\) there near the root. Using exact moment integration by parts, the reverse-entropy calculation bounds
\[
 .02946791780432<P_\infty(e_c)<.02946791780435 .
\]
The coefficient at fixed \(L\) and exactly \(s=0\) still contains the terminal correction. The displayed number is the limiting smooth orientation expression, not the critical finite-depth coefficient. At \(e=.673\), the actual finite coefficient at \(L=512\) belongs to \((-.01636,-.01635)\), while at \(L=1024\) it belongs to \((.02780,.02782)\). At \(e=.68,L=128\) it belongs to \((.03847,.03849)\). [Arb code](certify.py) and [output](certify.log)

[증명] Along the unrestricted one-state variance as \(e\downarrow e_c\), or any smooth stable-field trial approaching the same marginal moments and law from \(s>0\), continuity preserves \(P_\infty>0\). For \(Ls\to\infty\) and \(s\to0\), the terminal term \(kA^3\sim d_c^4/(L^6 s^7)\), while \(A^4/(4kA^3)\to0\). Consequently at \(L\gg s^{-7/6}\) the resonant finite history has positive quartic coefficient. If \(L s^{7/6}\to y>0\), the competition is between \(P_\infty(e_c)\) and \(d_c^4/y^6\). In particular the terminal truncation with \(L\gg s^{-3/2}\) needed for the entropy-optimal cubic single-state cost has positive local pair excess at small nonzero overlap. This disproves product maximality for this family, including its restrictions to exact energy and variance. For each fixed such depth and energy, continuity also excludes an open neighborhood of the terminal detuning zero, by retaining a fixed witness overlap. Its width is unquantified. A distinct terminal history, a depth-dependent detuning outside that neighborhood or a different subset of spins requires independent analysis.

[수치만] [quartic.py](quartic.py) implements the Gaussian row-density expansion and successively changes each Jacobi cell by the orthogonal-polynomial update, keeping its fourth-order series. The 80 finite-depth evaluations include 8 energies and depths 1 to 512. [Table](quartic.csv)

## An overlap witness uniform across cost-preserving terminal detunings

[증명] Keep the equality prefix but allow *both* coordinates of the last cell to vary: \(a_L=-r_L-\eta, b_L=1+\beta>0\). Test the pair with the same edge moments \(W_i=2^i q\). At this terminal site \(\phi_{L+1}^2=hA\), \(h=(1+\eta)^2/(1+\beta)\). The adjacent polynomial product is now \((1+\eta)A\). The unchanged overlap kernel through site \(L\) again gives \(t=A\lambda/(1+k\lambda)\). The modified cell after the edge moment update is
\[
 a'_L=t-r'_L-\eta(1-t),\qquad b'_L=(1+\beta)(1+ht)(1-t).
\]
Subtracting its single cost, the exact total pair Gaussian cost above twice the single cost is
\[
 \tfrac12\log(1-q^2)+D_{\eta,\beta}(t_+)+D_{\eta,\beta}(t_-),\qquad
 2D_{\eta,\beta}(t)=(1+2\eta-\beta)t-\tfrac12(1+\eta)^2t^2-\log(1+ht),
 \quad t_\pm=\frac{\pm Aq}{1\pm kq}.
\]
Direct substitution in the scalar terminal cost proves the formula, using the same telescoping prefix. In particular the linear coefficient of \(2D\) is \(-(\eta-\beta)^2/(1+\beta)\). Uniformly for small real \(t,\eta,\beta\),
\[
 |D_{\eta,\beta}(t)|\le C[(|\eta|+|\beta|)^2|t|+
 (|\eta|+|\beta|)t^2+|t|^3].
\]
For \(q=s/4\) we have \(kq\to d_c/4<1\) whenever \(Ls\to\infty\). This also keeps the normalized finite Hankel matrices positive: their limiting rank-one perturbation criterion through degree \(L+1\) is \(1-q(k+hA)>0\). All independent signs are thus legitimate trials with their pinned energies and variances.

If \(s\to0,\ L\gg s^{-3/2},\ |\eta|+|\beta|=O(s^{3/2})\), then \(A=o(s)\) and \(|t_\pm|=o(s^2)\). The two terminal corrections are \(o(s^4)\). The orientation plus counting term minus \(\log(1-q^2)/2\) equals \(P_\infty(e)q^4+O(q^6)\), with the remainder uniform here because it comes solely from the fixed-dimensional row-entropy saddle at moment data in a compact neighborhood of the critical point. Its analytic implicit Hessian remains positive definite there. Hence the concrete witness \(q=s/4\) has pair excess
\[
 [P_\infty(e_c)/256+o(1)]s^4>0.
\]
This conclusion uses a pair trial and is sufficient to rule out product maximality even without locating the true maximum. The above terminal size includes all last-cell changes whose one-state correction stays \(O(s^3)\): the prefix costs \(f(s)-f(r_L)\ge0\), \(r_L=o(s^{3/2})\), and the last-cell cost controls \(a_L^2+(b_L-1)^2\) near its minimum. No spectral-gap assumption on the modified terminal is needed for this witness. Distributed changes of the earlier Jacobi history are outside this comparison.

[수치만] A separate finite-overlap computation evaluates the two entropy saddles by Gauss-Legendre quadrature on both row coordinates. It recomputes the channel costs from a Cholesky factor of the Gram matrix in the original orthonormal-polynomial basis, without a Uvarov update or Taylor expansion. For \(e=.68,L=128\) the ratios at \(q=.012,.008,.006\) are respectively .038434, .038460 and .038469. All three are positive. The same Gram check reproduces the detuned finite-cost identity at three choices including nonzero changes in both terminal entries. [Direct calculation](finite_q.py) and [output](finite-q.log)

[증명] There is a stronger statement when only the terminal diagonal moves and both spectral edges must stay inside the bulk. In that case \(0<\eta<\tau_L\) from the lower-edge pivot test. Put \(u_j=1+(j-1)s\). The same scalar recurrence gives
\[
 (u_Lu_{L+1}\tau_L)^{-1}
 =(u_1u_2\tau_1)^{-1}+\sum_{j=2}^L(u_{j-1}u_{j+1})^{-1}.
\]
The last sum telescopes to \([1+1/(1+s)-1/u_L-1/u_{L+1}]/(2s)\). For \(Ls\to\infty\), \(s\to0\) this gives \(\tau_L=O(1/(sL^2))=O(sA)\). At \(q=s/4\) we also have \(t_\pm=O(sA)\). The terminal correction is therefore \(O((sA)^3)=O(s^{-3}L^{-6})\). This is \(o(s^4)\) already when \(L\gg s^{-7/6}\). Thus the safe *diagonal-only* detuning cannot change the above local obstruction beyond the same depth scale as exact resonance. The two-parameter result in the preceding paragraph applies even without the edge-safety conditions at the cubic cost scale.
