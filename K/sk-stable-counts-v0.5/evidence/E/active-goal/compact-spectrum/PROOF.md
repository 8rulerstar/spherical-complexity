# Full spectral comparison for finite-history families

[증명] Suppose the Jacobi coefficients of a tagged spin are \(a_0=m,b_0^2=v,\ a_1=a,b_1^2=t\), with free continuation \(a_j=0,b_j=1\) thereafter. Assume \(2\mp a-t>0\) and \(v<(2\mp m)(2\mp a-t)\) at each edge. Then the resulting spectral measure is \(g\,d\sigma\) on the semicircle support, with
\[
  g(2\cos\theta)=\frac{vt}{|(2\cos\theta-m)(2\cos\theta-a-t e^{-i\theta})-v|^2}.
\]
Indeed the free Stieltjes transform has boundary value \(e^{-i\theta}\) in the convention \((z-J)^{-1}\). Eliminate the two boundary cells by continued fractions. Above and below the support the edge Schur complements have strict signs and the positive resolvent ordering away from the edge preserves them. The denominator has no interior zero since its imaginary part vanishes only at \(x=m\), where the real denominator is \(-v\). Thus the density is positive, bounded and continuous up to both edges. The typical semicircle and this specified single-spin spectrum can be imposed at the same one-site rate as the finite Jacobi and field-law gates. This follows either from the Haar one-spin entropy rate plus the free-tail finite sum rule, or by conditioning on the finite prefix and using typical convergence for the remaining independent GOE compression. The typical eigenvalue ceiling costs zero in the latter construction: the Schur complement outside a fixed neighborhood of the semicircle support converges to the strictly signed free continuation, and the complement has no exterior eigenvalues with high probability. The finite-dimensional prefix frame is independent of the residual matrix orientation.

[증명] Write \(w=(q,A_0,C)\) for normalized cross moments and \(l(x)=(1,(x-m)/\sqrt v,(x-m)^2/v)\). Every signed cross spectral density \(h\) obeys \(|h|\le g,\ \int l h\,d\sigma=w\). Relative to twice the single spectral cost, the matrix Dirichlet rate contains the term \((\log(1-q^2)-\int\log[1-(h/g)^2]d\sigma)/2\). Put
\[
 \psi(x)=(\sqrt{1+4x^2}-1-\log[(1+\sqrt{1+4x^2})/2])/2 .
\]
This is \(\max_{|y|<1}[xy+\log(1-y^2)/2]\). Consequently an upper on the integral term divided by two is \(\inf_c[\int\psi(g\,c\cdot l)\,d\sigma-c\cdot w]\). The factor of two in the contact derivative is included in the numerical program. [Haar two-spin spectral rate](../pair-spectrum/PROOF.md)

[증명] To compare to the raw two-field row formula \(B_0-H\), replace its GOE two-column moment cost by the above relative spectral cost. In the two orthogonal channels the independent leading diagonal and independent projected Gaussian column norms give
\[
 K_{\rm pair}=\sum_{s=\pm1}\{M_s^2/4+(\beta_s-1-\log\beta_s)/2\},\
 M_s=m+s\sqrt v A_0/(1+s q),\quad
 \beta_s=v[1+s C-A_0^2/(1+s q)]/(1+s q).
\]
Two-channel mixed moments are zero, and the corresponding finite-dimensional Gaussian/Gram densities yield the indicated rate at this target. The angular law of the two columns given their Gram and projections is Haar in the complement in either construction; hence the row contribution at fixed moments is identical. Put \(K_1=m^2/4+(v-1-\log v)/2\). An available additional term in the pair excess over its own twice-single-state rate is therefore
\[
 K_{\rm pair}-2K_1-\tfrac12\log(1-q^2)
   +\inf_c\{\int\psi(g\,c\cdot l)\,d\sigma-c\cdot w\}.
\]
This furnishes a finite-dimensional dual upper for each \(q,A_0,C\). On \(|q|\) near one the conditional high-overlap tests can also be used by dropping the full spectral gate from the two-state upper, since the single exponent has the same cost as the finite prefix. Optimality of the resulting bound for unrestricted states remains open.

[수치만] At .755 the radial Hessian at the product gives \(-1/(2\int g^2d\sigma)=-.00764364863344\), agreeing with the finite gate. At .757 the edge denominator is small enough that 260 and 580 semicircle nodes visibly bias this coefficient; 1,500 nodes give \(-.00089982194\). At .758 and deeper points the samples contain positive candidate pair excesses. Direct saddle evaluation is poorly conditioned at some large overlaps; uncertified samples are for choosing future trials. [Dual and comparisons](profile.py) · [Stationary scan](scout.py) · [Values](scout.log)
