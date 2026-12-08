# A state-dependent Gaussian quadratic form near the energy boundary

[증명] Write \(m=2e\), \(d=2-m\), \(V(e)\) for the variance of the positive truncated unit normal of mean \(m\), \(D(e)=V(e)-d\), and \(\Sigma(e)\) for the unrestricted single-state annealed rate. Put \(v_c=V(e_c)\), let \(\mu_c\) be that truncated law at \(e_c\), and set
\[
 K=\operatorname{Var}_{\mu_c}(h^2)-\operatorname{Cov}_{\mu_c}(h^2,h)^2/v_c .
\]
For the local high-probability lower exponent \(\underline s(e)\) of the stable count we obtain
\[
 \limsup_{e\downarrow e_c}
 \frac{\Sigma(e)-\underline s(e)}{(e-e_c)^2}
 \le \frac{D'(e_c)^2}{2(K+2v_c^2)}=2.6821967701\ldots .
\]
The variance-only lower gives \(D'(e_c)^2/(2K)=5.9446649524\ldots\). The order is \(n\to\infty\), shrinking energy windows at fixed \(e\), then \(e\downarrow e_c\). This is a lower bound on the count. The proof uses the existing quartic sign and compact-overlap comparison at \(e_c\). [Critical comparison](../../map/METHODS.md) · [Independent curvature computation](../krylov-audit/)

## Single-state cost and conditional pair weight

[증명] Work in full GOE, of off-diagonal variance \(1/n\) and diagonal variance \(2/n\). For the unit spin \(u=x/\sqrt n\), set \(m_x=\langle u,Au\rangle\), \(v_x=\|Au-m_xu\|^2\), \(w_x=(Au-m_xu)/\sqrt{v_x}\), \(d_x=\langle w_x,Aw_x\rangle\). Our windows have \(v_x>0\). Conditional on \(Au\), the compression to \(u^\perp\) is an independent GOE with the same scale. Thus \(d_x\) is \(N(0,2/n)\), independent of this state's fields. Multiply the usual linear/quadratic row weight by \(\exp(na d_x/2-na^2/4)\), with fixed \(a\), and impose \(|d_x-a|<h_0\), together with row mean and variance windows of width \(h_0\) around \(m,v\). The normalized expectation of the added factor with its window tends to one. The base one-state tilts center the two row moments; their fixed-width windows retain a factor tending to one. Undoing all weights gives the single-state raw exponent \(S(e,v)-a^2/4-O(h_0)\) at zero margin, where \(S\) denotes the fixed-mean, fixed-variance field entropy.

For two unit spins, \(U=[u_1,u_2],\ H=AU,\ Q=U^{\mathsf T}U,\ P=UQ^{-1}U^{\mathsf T}\). Conditional on \(H\), the matrix mean is \(M=AP+PA-PAP\), and its residual is independent compressed GOE on \(P^\perp\). Put \(\mu_i=w_i^{\mathsf T}Mw_i\). The conditional covariance of the two quadratic forms is \(2[w_i^{\mathsf T}(I-P)w_j]^2/n\). Dropping the two Rayleigh windows when bounding the central pair gives the exact conditional multiplier \(\exp(nG)\), with
\[
 G=\tfrac a2(\mu_1+\mu_2)+\tfrac{a^2}{4}
 \Big(\sum_{i,j}[w_i^{\mathsf T}(I-P)w_j]^2-2\Big).
\]
Every entry depends only on \(q\) and the two agreement blocks' sample means, separate second moments, and mixed moment. The normalization in each \(w_i\) uses its own realized mean and variance. Individual field windows ensure \(v_i\ge v_c/2\) and bound all block moments on any small fixed \(|q|\)-interval.

Let \(Y(q)\) be the vector of these row moments at the unperturbed canonical block populations and their maximizing shifts, for the \(q\)-dependent field tilts of the critical upper trial. Their increments from the one-state tilts are \(O(q^2)\). At \(q=0\) both populations are independent products of the target single-row law. At this point \(S_i=U^{\mathsf T}w_i=0,\ H_j^{\mathsf T}w_i=0\) for \(i\ne j\), and \(w_1^{\mathsf T}w_2=0\). As a function of row statistics \(G\) and its gradient vanish there. Indeed \(S_{ii}=0\) identically, \(Q=I\), and the diagonal residual length is \(1-S_i^{\mathsf T}Q^{-1}S_i\). In the other terms both factors vanish, or an off-diagonal entry of \(Q^{-1}\) vanishes. Analyticity on a neighborhood and boundedness on the gated compact set give, for \(T\) the distance from the population vector,
\[
 G_{\rm emp}\le G(Y(q))+C|a|(|q|T+T^2).
\]
For \(T\) outside the Taylor neighborhood, increase \(C\), using \(\|M\|\le3\|AP\|\) and the bound on \(\|AP\|\) from \(H,Q^{-1}\) on the two gates.

[증명] Under the base canonical pair law \(T\) has tails \(C_1e^{-c_1nt^2}\) up to every fixed cutoff, uniformly in the small overlaps and tilts. The bridge bounds each block marginal by a constant times an independent row product, and the shift integral is strongly log-concave up to bounded factors. Choose \(|a|\) small enough that \(C|a|T^2\le c_1T^2/4\); completing the square bounds \(C|a||q|T\le c_1T^2/4+C'a^2q^2\). Integration gives a bounded factor times \(\exp[n(G(Y(q))+C'a^2q^2)]\) relative to the base pair mass. The empirical cutoff is fixed on the field windows. One may also absorb its complement using the compact growth bound above. Changing to the \(q\)-dependent row tilts costs \(O(h_0q^2)\) per site beyond the moment-matched constant. Thus the fixed-overlap binomial prefactor \(O(n^{-1/2})\) is retained. [Finite-size concentration with the shared cross sum](../krylov-concentration/PROOF.md)

## Central curvature

[증명] At the exchange-symmetric populations write \(c(q)=\langle w_1,u_2\rangle=\langle w_2,u_1\rangle,\ j(q)=\langle w_1,w_2\rangle\). The shift maximizers are \(z_\pm=e\pm s q+O(q^2),\ s=ev/(2-v)\); their block means are \(2z_\pm\). In a single block the covariance derivative in its signed correlation equals \(v^2\) at zero. The correlation score of the independent Gaussian pair is the product of its two shifted coordinates; only the product of centered terms survives in the covariance derivative. Shift derivatives give zero. Consequently \(c'(0)=2s/\sqrt v,\ j'(0)=v\); the actual population means and variances are even and match their targets at zero. Expanding
\[
 \mu_i=2S_i^{\mathsf T}Q^{-1}H^{\mathsf T}w_i-
 S_i^{\mathsf T}Q^{-1}(U^{\mathsf T}H)Q^{-1}S_i
\]
gives \([q^2]\mu_i=m(2s/\sqrt v)^2+4s(v-1)\); for \(j\ne i\), \(H_j^{\mathsf T}w_i=m c+\sqrt v\,j(q)\) up to cubic order. At criticality \(m=2-v,\ s=v/2\), giving \(v_c^2>0\). The term of order \(a^2\) in \(G(Y(q))\) is even and \(O(a^2q^2)\). Analyticity gives uniformly for margin \(b\) and parameters near criticality
\[
 G(Y(q))=a[v_c^2+O(|e-e_c|+|v-v_c|+b)]q^2+O(|a|q^4+a^2q^2).
\]

The base canonical upper including tilt undo has quadratic coefficient
\[
 T_2(e,v)=\frac{v(2-v+m)}{2(2-v)}(m+v-2).
\]
At the critical parameters the calibrated upper has strictly negative quartic coefficient including the shift-supremum correction. Thus on some fixed \(|q|\le q_0\) it is at most \(T_2q^2-c_0q^4\) for all nearby parameters, by continuity of the fourth derivatives. Use the true shift supremum for the continuation, or adjust the linear trial shift slope to \(ev/(2-v)\) throughout. At the critical point the calibrated trial upper and the true supremum agree through quadratic order, so the true supremum inherits the negative quartic bound. The constant term, odd terms and quadratic identity are exact throughout the neighborhood. The concentration argument uses the actual shift maximizers; their partition functions can still be bounded by the earlier trials with squared-derivative correction. [Base identity, quartic sign and remainder](../../map/center/PROOF.md)

## Choice of gate and amplification

[증명] Write \(x=2v_c^2/(K+2v_c^2)\), choose \(v=d+xD,\ a=-xD/v_c-D^{3/2}\). Then \(0<x<1,\ 0<D,\ v<V\) for all sufficiently small \(e-e_c>0\). The one-state quadratic tilt is negative. At zero margin the combined central upper has coefficient at most
\[
 v_c xD+a v_c^2+O(D^2)=-v_c^2D^{3/2}+O(D^2)<0 .
\]
The quartic bound absorbs the \(O(|a|q^4)\) term. Choose \(b>0\) sufficiently small, then \(h_0>0\) sufficiently small, preserving these strict inequalities and the moment-matched law. On the remaining compact overlaps the critical restricted pair upper has a strict gap; finitely many strict dual trials retain it by continuity. On both Rayleigh windows their weight product is at most \(\exp[n(a^2/2+|a|h_0)]\), absorbed by the compact gap. Near \(|q|=1\), on all the gates the canonical weights vary by only \(\exp[O(nh_0)]\), and the unweighted one-state exponent tends to the positive \(\Sigma(e_c)\). Hamming counting therefore covers a fixed neighborhood of the endpoints. [Noncentral and endpoint comparison](../../map/METHODS.md)

Summing the negative quadratic central bound cancels the \(n^{-1/2}\) binomial prefactor. This gives a bounded second-moment ratio at each fixed \(e,b,h_0\). Paley–Zygmund and weight undo on the windows give the raw lower with positive probability. Drop the Rayleigh and variance gates, retaining the positive stability margin and the energy window. Removing the independent GOE diagonal changes all aligned fields by at most its maximum absolute entry \(o_{\mathbb P}(1)\) and changes all energies by \(o_{\mathbb P}(1)\). Retain half the margin and enlarge the narrow window inside the requested open energy interval. The ordinary energy and margin order-statistic concentration of the hollow model now amplifies to high probability. The positive margin and auxiliary widths may be made arbitrarily small at each fixed \(e\). [Pinned concentration result](../../sources/sk-stable-counts-v0.3.3.tex)

Finally, at fixed mean the derivative of variance in the quadratic tilt equals \(K_e=\operatorname{Var}(h^2)-\operatorname{Cov}(h^2,h)^2/V>0\). The entropy dual gives \(S(e,v)=\Sigma(e)-(V-v)^2/(2K_e)+O(|V-v|^3)\). Since \(K_e\to K\), including the Rayleigh cost \(a^2/4\) gives leading loss \((1-x)^2/(2K)+x^2/(4v_c^2)=1/[2(K+2v_c^2)]\) in units of \(D^2\). Use \(D=D'(e_c)(e-e_c)+O((e-e_c)^2)\) to obtain the claim.
