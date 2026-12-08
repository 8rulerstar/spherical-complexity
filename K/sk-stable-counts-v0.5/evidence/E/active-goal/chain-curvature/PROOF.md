# Overlap curvature of a finite Jacobi constraint

[증명] Fix a finite depth and take the shrinking-window, exponential-rate limit. For a GOE matrix with entry variances \(1/n\) off the diagonal and \(2/n\) on it, prescribe the same scalar Jacobi history to both spin vectors. Write \(a_0=m, b_0=v>0\), with \(b_i\) denoting the squared off-diagonal. Prescribe the entries through \(a_L,b_L\), and continue by \(a_i=0,b_i=1\) for \(i>L\). Fix the positive-field spin constraints of the row calculation, at equal mean and variance, with a nondegenerate one-state truncated Gaussian tilt. Write \(\sigma\) for the standard semicircle law on \([-2,2]\).

Suppose the scalar free continuation has neither a discrete eigenvalue outside the bulk nor a resonance at either edge. Write its spectral law as \(g\,d\sigma\). The local pair excess after optimizing all cross moments has coefficient
\[
 \boxed{B_L=-\frac1{2\int g^2\,d\sigma}}.
\]
The excess includes the combinatorial entropy of the two spins, and is measured from twice the one-state exponent. The formula is for the local variational branch through the product at overlap zero. Sign at noncentral overlaps and concentration of the count require separate estimates.

## Finite moments and two real Gaussian channels

[증명] Put \(N=2L+2\). Knowledge of the single-state moments \(m_k=u^t A^k u,\ 0\le k\le N\) is equivalent to the prescribed Jacobi data. Here \(m_0=1,m_1=m,m_2=m^2+v\). Gram-Schmidt applied to the polynomial basis recovers the coefficients, smoothly as long as the squared norms are positive. For two spins \(u,t\) let \(W_k=u^tA^kt,\ W_0=q\). Their moment Gram matrices have equal diagonals and are simultaneously diagonalized by sums and differences of the spins. The orthonormal channel vectors \((u\pm t)/\sqrt{2(1\pm q)}\) have scalar moments
\[
 h_k^\pm=(m_k\pm W_k)/(1\pm q)
\]
and zero mixed moments through degree \(N\).

Write \(C(h)=\sum_{i=0}^L [a_i(h)^2/4+(b_i(h)-1-\log b_i(h))/2]\). The Gaussian cost of the two moment histories including their zero mixed moments is \(C(h^+)+C(h^-)\). To see this, expose the two-dimensional block Lanczos recurrence. In an orthonormal basis adapted to the block, its current diagonal block is a fresh GOE block of size two. Its remaining columns, after removing the exposed blocks, form an \((n-O(L))\)-by-two independent Gaussian array of variance \(1/n\). Thus the large-deviation costs for the current diagonal block \(T\) and the Gram matrix \(S\) of the residual columns are \(\operatorname{tr}(T^2)/4\) and \(\operatorname{tr}(S-I-\log S)/2\). For the second expression the Gram density is proportional to \((\det S)^{(n-O(L)-3)/2}e^{-n\operatorname{tr}S/2}\) on positive matrices; normalization follows by its minimum at \(I\). Rotate the remaining independent block into the residual basis and iterate. Zero mixed channel moments make every target \(T,S\) diagonal by polynomial Gram-Schmidt, including after taking the positive square root of \(S\). Their diagonal entries are the scalar channel coefficients. The Jacobian of the finite-dimensional moment reparametrization has zero per-site log cost locally. Isotropy of the unexposed block makes the distribution of the initial residual directions conditional on the full moment matrices the same as conditional on the two lowest nonconstant moment matrices. This proves the cost and permits a separate calculation of the spin-coordinate row constraint.

## Reverse entropy of the scalar free continuation

[증명] For any nearby scalar channel moments let \(J\) be the \((L+1)\)-by-\((L+1)\) Jacobi truncation. Let \(E_{LL}\) project onto its last coordinate and set
\[
 Q(z)=\det[I-zJ+z^2(I-b_LE_{LL})],\quad
 g(2\cos\theta)=\frac{\prod_{i=0}^L b_i}{|Q(e^{-i\theta})|^2}.
\]
Schur complementation against the free terminator gives the scalar Stieltjes transform. Iterating the imaginary-part formula for \(G_i=1/(x-a_i-b_iG_{i+1})\) gives the displayed density. Zeros of \(Q\) inside the unit disk represent an exterior eigenvalue, and zeros at \(\pm1\) give an edge resonance. Under the stated strict assumption \(Q\) is zero-free on the closed unit disk, also for nearby moments. The continuous branch \(\log Q(0)=0\) has coefficient
\[
 [z^2]\log Q=-\tfrac12\sum_i a_i^2-\sum_i(b_i-1).
\]
In fact this equals \(\operatorname{tr}(I-b_LE_{LL}-J^2/2)\). Under \(x=2\cos\theta\) the semicircle weighs \((1-\cos2\theta)d\theta/\pi\), so Fourier integration gives \(C(h)=-\tfrac12\int\log g\,d\sigma\). Also \(1/g\) is a polynomial in \(x\) of degree at most \(N\), by symmetry of the Laurent polynomial \(Q(z)Q(z^{-1})\). Consequently \(g\) minimizes \(-\int\log f\,d\sigma\) over positive densities \(f\) with the given moments through \(N\). Indeed \(\int(f-g)/g\,d\sigma=0\), and the tangent line inequality for \(-\log\) proves the claim.

Write \(g_\pm\) for the free densities of the normalized channels and \(D_\pm=(1\pm q)g_\pm\). Set \(f=(D_++D_-)/2,\ w=(D_+-D_-)/2\). Their moments are \(m_k,W_k\). At the product \(f=g,w=0\). Near it, exchange of channels under \((q,W)\mapsto-(q,W)\) and smoothness in the moment data yield \(f-g=O(\|W\|^2), w=O(\|W\|)\) in uniform norm, where \(W\) includes \(W_0=q\). Also \(\int(f-g)/g\,d\sigma=0\) identically. We obtain
\[
 C(h^+)+C(h^-)-2C(m_\bullet)
 =-q^2/2+\tfrac12\int (w/g)^2\,d\sigma+O_L(\|W\|^4).
\]
Odd terms vanish by channel exchange. This calculation uses the finite GOE moment law directly. No hypothesis on the entire disorder spectrum or on the two spins' spectral measures beyond moment \(N\) is imposed.

## Spin-coordinate contribution

[증명] To retain all field degrees of freedom, put \(z_u=(A-m)u/\sqrt v,\ c=z_u^tt,\ j=z_u^tz_t\). Then \(W_1=mq+\sqrt v\,c,\ W_2=m^2q+2m\sqrt v\,c+vj\). With only \(m,v\) fixed, the local pair excess at prescribed \(q,c,j\) has expansion
\[
 F_0=-vq^2+m\sqrt v\,cq+vjq
    -(2-v)c^2/2-j^2/2+O_3.
\]
The entropy contraction proving this expansion uses positive fields on each overlap block with their two unrestricted empirical marginals subject to the fixed means and variances. The covariance of the two signed statistics at the product is diagonal after centering. The cost of the signed mean and covariance is \(c^2+j^2/2\) to quadratic order. The full density derivation, including pooled unsigned statistics, is given in [the row calculation](../krylov-audit/PROOF.md).

The two-channel Gaussian cost with only these moment constraints uses diagonals \(T_\pm=m\pm\sqrt v\,c/(1\pm q)\) and squared residual lengths \(S_\pm=v(1\pm j)/(1\pm q)-vc^2/(1\pm q)^2\). The excess cost over two singles equals
\[
 -m\sqrt v\,cq+vc^2/2+(v-1)(q^2-qj-c^2)+(j-q)^2/2+O_3.
\]
Adding this to \(F_0\) leaves \(-q^2/2+O_3\), the row-orientation and counting contribution after the Gaussian channel cost has been removed. This contribution is the same conditional on the longer histories, by block isotropy above. Subtracting the longer channel cost therefore yields \(-\int (w/g)^2d\sigma/2\) to quadratic order.

[증명] Since \(q=\int w\,d\sigma\), Cauchy-Schwarz gives \(\int(w/g)^2d\sigma\ge q^2/M\), \(M=\int g^2d\sigma\). Equality to this order is achievable. Put \(w_*=q g^2/M\). For small \(|q|\) the trial channel densities \((g\pm w_*)/(1\pm q)\) are positive and normalized. Their finite moments are admissible. Reverse-entropy minimality of each free completion gives a pair cost at most the value of the trials, which agrees to second order with the bound. All cross moments obey \(|W_k|\le \|x^k g\|_2\|w/g\|_2\), so at fixed \(q=0\) the quadratic form is strictly negative on nonzero moment directions. The implicit function theorem gives a smooth local maximum and justifies slope optimization. The maximizing slopes are \(W_k/q=\int x^kg^2d\sigma/M+O(q)\). These conclusions concern fixed finite depth, with constants allowed to depend on the whole history.

## Edge contact and depth growth

[증명] Consider the entropy-minimizing prefix with \(d=2-m,\ v=d(1+s)\), \(0<s<1\). For \(j\ge1\) put \(r_j=s/(1+(j-1)s),\ a_j=r_{j+1}-r_j,\ b_j=1-r_{j+1}^2\) for \(j<L\). The terminal cell is \(a_L=-r_L-\eta,\ b_L=1\) with free continuation. The resonance is at \(\eta=0\). For \(\eta>0\), upper-edge pivots of \(2-J\) increase in the sense of positive forms. The free terminal determinant then has no zero at or above 2. At the lower edge, left elimination of \(2+J\) gives a pivot \(1+r_2+\tau_1\) after cell 1 when that cell is an interior cell, or a final pivot \(1+\tau_1-\eta\) if \(L=1\), where \(\tau_1=1-s-v/(2+m)\). In general the intermediate pivot after cell \(j\) is \(1+r_{j+1}+\tau_j\). This gives
\[
 \tau_j=\frac{(1-r_j)\tau_{j-1}}{1+r_j+\tau_{j-1}}\quad(j\ge2).
\]
The terminal lower-edge pivot before attaching the free tail is \(1+\tau_L-\eta\). Thus in the range \(\tau_1>0,\ 0<\eta<\tau_L\) both edges are strict. A mutation \(\eta>\tau_L\) puts a bound state below the lower edge.

[증명] At contact, \(Q(1)=0\) is a simple zero. For example, if \(p_j\) are the monic Jacobi polynomials normalized by \(p_0=1,p_1=x-m\), telescoping the left pivots gives \(p_L(2)=d/[1+(L-1)s]>0\) and \(p_{L+1}(2)=p_L(2)\). At \(x=2\cos\theta\), the imaginary part of \(p_{L+1}(x)-e^{-i\theta}p_L(x)\) is \(p_L(2)\theta+O(\theta^3)\). Its real part at \(\theta=0\) is exactly \(\eta p_L(2)\). From these expansions, for a sufficiently small fixed neighborhood and fixed \(L\),
\[
 g_\eta(x)\le C_L/(\eta^2+2-x),\qquad
 g_0(2\cos\theta)\sim
 \frac{(1+(L-1)s)(1+Ls)}{d\,\theta^2}.
\]
The coefficient follows from \(\prod b_i=v(1+Ls)/[(1+s)(1+(L-1)s)]\). At \(q=0\), replace \(x^k\) with \(x^k-2^k\) in the Cauchy-Schwarz bound on \(W_k\). The norms \(\|(x^k-2^k)g_\eta\|_2\) are uniformly bounded as \(\eta\downarrow0\). The cross-moment Hessian at fixed zero overlap therefore remains strictly negative, for fixed \(L\), including at \(\eta=0\) by continuity. The finite Jacobi cost and row-orientation expansion are analytic in the finite positive moment data independent of edge roots, so the local maximizing cross moments and profiled coefficient extend smoothly to contact. There \(M_\eta\to\infty\) and \(g_\eta^2\,d\sigma/M_\eta\) converges weakly to the unit mass at 2. Thus \(B_L=0\) and \(W_k'(0)=2^k\) at contact. This is an exact zero for the finite hard-history branch. The profile is even under simultaneous sign reversal of \(q,W\), corresponding to reversing the second spin. Its quartic coefficient can be evaluated directly along \(W_k=2^k q\): the difference between the true saddle and this line is \(O(q^3)\), and its contribution to the value begins at order six.

[증명] For any strictly safe completion of the indicated prefix, put \(F_i(z)=G_i(z+1/z)/z\), where \(G_i\) is the tail Stieltjes transform. The transfer is \(F_i=1/[1-a_iz+z^2(1-b_iF_{i+1})]\). For the infinite equality path one checks by substitution
\[
 F_j=\frac{1-(1-r_{j+1})z}{1-(1-r_j)z},\qquad
 F_0=\frac{1-(1-s)z}{(1-z)^2(1-rz)},\qquad r=m-1-s.
\]
The infinite root measure has an edge atom of weight \(s/(d+s)\), obtained by taking \((x-2)G_0(x)\) as \(x\downarrow2\). Chebyshev moments \(\gamma_k=[z^k]F_0=\int U_k(x/2)g(x)\,d\sigma(x)\) through \(2L\) depend only on the prefix: a closed Jacobi walk visiting the terminal diagonal has length at least \(2L+1\). Thus \(\gamma_k=\sum_{i=0}^k r^i(1+s(k-i))\) for \(k\le2L\). If \(0\le r<1\), Bessel's inequality gives
\[
 0<-B_L\le\frac{1}{2\sum_{k=0}^{2L}(1+sk)^2}.
\]
In the regime \(L\gg s^{-3/2}\) needed to approximate the cubic single-state cost by this terminal construction, the right side is \(o(s^{5/2})\). This precludes a strictly negative quadratic coefficient bounded away from zero uniformly in depth and detuning. It leaves open a central comparison with a shrinking radius, or a higher-order estimate.

[증명] The Jacobi argument fixes both states' moment histories because the counted single-spin family already imposes those moments. Equal diagonals are a consequence of taking both single-state windows to the same target; the cross moments \(W_1,\ldots,W_N\) still vary freely. This argument does not optimize over different depths in a macroscopic energy band. Exact bivariate row windows require taking the zero-width limit after the exponential-rate limit. It supplies neither a finite-size second-moment ratio nor a quenched lower or a transfer to hollow GOE by itself.

[구간산술 인증] The rational computations in [check.py](check.py) are exact, with a separate direct integral using floating-point quadrature. For \(F_0=P/Q\), Parseval gives \(M=\sum_{k\ge0}\gamma_k^2\). Set \(R_h=\sum_{k\ge0}\gamma_{k+h}\gamma_k\); multiplying the recursion \(QF_0=P\) by \(\gamma_k\) and using \(\gamma_k=0\) at negative indices gives \(\sum_{j=0}^{\deg Q}Q_j R_{|h-j|}=\sum_{k\ge0}\gamma_kP_{k+h}\) for \(0\le h\le\deg Q\). The finite rational systems used are all nonsingular, and \(M=R_0\). A separately iterated semicircle Stieltjes integral computes \(M=(2/\pi)\int_0^\pi[\operatorname{Im}G_0(2\cos\theta+i0)]^2d\theta\). Each test switches \(\eta=\tau_L/4\) to \(2\tau_L\) and tests the sign of the actual lower-edge determinant. Run \(\mathtt{python\ -B\ check.py}\) with python-flint and SciPy. [Results](susceptibility.csv) and [terminal output](check.log)
