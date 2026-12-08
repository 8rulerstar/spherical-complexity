# A power-law upper bound for the SK energy shell

[증명] Put \(H(x)=n^{-1/2}\sum_{i<j} g_{ij}x_ix_j\), \(p(b)=\lim_n n^{-1}E\log\sum_x e^{bH(x)}\), and \(P=\lim_n n^{-1}\max_x H(x)\). All logarithms are natural. For every inverse temperature \(b>0\) and energy deficit \(d>0\),
\[
 0\le p(b)-bP\le {1\over 3b^2},\qquad
 \limsup_n n^{-1}\log\#\{x:H(x)/n\ge P-d\}
    \le (3/2)^{2/3}d^{2/3}.
\]
The second assertion holds in probability and almost surely under any coupling of the disorders. It holds for every subset, including the single-flip stable states. For a shrinking shell in the iterated limit one may substitute the lower edge and then send the width to zero. This is an upper estimate. Positivity or existence of the local stable count at a prescribed energy below \(P\) requires a separate argument.

## The final plateau and the derivative

[증명] Use the finite-temperature Parisi formula with physical field coordinate \(x\), terminal data \(f_b(x)=b^{-1}\log(2\cosh bx)\), and physical cumulative mass \(\gamma=b\mu([0,q])\). The backward equation is \(\Phi_q=-(\Phi_{xx}+\gamma\Phi_x^2)/2\), with heat variance one. A constant missing diagonal Gaussian produces a spin-independent shift in energy and leaves the limiting pressure unchanged. A minimizing probability measure exists by compactness and continuity. Write \(Q=\max\operatorname{supp}\mu\) and \(a=1-Q\). On the plateau \([Q,1]\) the recursion is exact since the heat semigroup sends \(\cosh(bx)\) to a scalar multiple of itself. The pressure in energy units is
\[
 {p(b)\over b}={\cal T}_{\gamma,[0,Q]} f_b(0)
   -\tfrac12\int_0^Q q\gamma(q)\,dq+{b\over4}(1-Q)^2.
\]
Here \({\cal T}f\) is the time-zero solution of the same equation stopped at \(Q\) with terminal data \(f\). The PDE on this stopped interval will always use \(f_b\). Its derivative in space coincides with that of the full solution. [Talagrand, Theorem 1.1](https://annals.math.princeton.edu/wp-content/uploads/annals-v163-n1-p04.pdf#page=4)

Let \(X_0=0\), \(dX_q=\gamma(q)\Phi_x(q,X_q)dq+dW_q\). The support-point condition gives \(E\tanh^2(bX_Q)=Q\), hence \(Q<1\). For completeness, the derivative of the variational functional along a convex mixture of two probability measures is
\[
 {b\over2}\int_0^1(\alpha'-\alpha)(q)\,[E\Phi_x(q,X_q)^2-q]dq,\qquad \alpha=\gamma/b.
\]
It follows by subtracting the two backward equations, dividing by the mixture parameter, and using the diffusion with the mean of the two spatial gradients in the drift. Thus the continuous function \(r\mapsto\int_r^1(E\Phi_x(q,X_q)^2-q)dq\) attains its global minimum on the support of \(\mu\), by testing every probability measure. An interior support point has zero derivative. The endpoint 1 cannot minimize because its left derivative is \(1-E\tanh^2(bX_1)>0\). At \(Q=0\) use zero external field and spin-flip symmetry. These calculations agree with the support criterion of Auffinger and Chen. [Auffinger and Chen, Theorem 5](https://arxiv.org/pdf/1303.3573)

When \(b'<b\), the trial cumulative mass \(\min(\gamma,b')\) on \([0,Q)\) followed by \(b'\) on \([Q,1]\) is admissible at \(b'\). Because \(\gamma(q)<b\) at each \(q<Q\), its change on \([0,Q)\) has \(L^1\) norm \(o(b-b')\) by dominated convergence. Its effect on both the stopped action and the recursion is \(o(b-b')\). For the latter the PDE subtraction bounds the change by half this norm using \(|\Phi_x|\le1\). The drifted diffusion gives
\[
 \partial_b {\cal T}_{\gamma,[0,Q]}f_b(0)
 = E[\partial_b f_b(X_Q)]=-b^{-2}E[s(bX_Q)],\qquad
 s(u)=\log(2\cosh u)-u\tanh u.
\]
One justification of the derivative is to subtract the two equations with the same \(\gamma\). The difference solves a linear backward equation with drift \(\gamma(\Phi_x+\widetilde\Phi_x)/2\). Its terminal quotient converges uniformly since the second derivative of \(f_b\) in \(b\) is bounded uniformly in \(x\) for \(b\) in a positive compact interval. The gradients converge uniformly by uniform convergence of the solutions and a common spatial second-derivative bound. A bound is \(0\le\Phi_{xx}\le B(1-\Phi_x^2)\) when \(b,\|\gamma\|_\infty\le B\). For a constant-mass recursion with mass \(c\), its second derivative is the tilted mean of the previous second derivative plus \(c\) times the tilted variance of the previous gradient. This proves the bound by induction for steps. Approximation in \(L^1\) and the uniform difference estimate extend it to measurable coefficients in the weak derivative sense. The common Lipschitz drift bound gives convergence of the diffusions by coupling them with the same Brownian motion. The same argument justifies the above measure derivative, with source \(\tfrac12(\gamma'-\gamma)\Phi_x^2\).

Divide the trial inequality for \(p(b')/b'-p(b)/b\) by the negative number \(b'-b\). The left derivative of \(p/b\) is bounded below by \(-b^{-2}E s(bX_Q)+a^2/4\). For \(b'>b\) the unchanged \(\gamma\) below \(Q\) is admissible, so the right derivative is bounded above by the same expression. Convexity of \(p\) gives the reverse ordering of its two one-sided derivatives. Consequently the derivative exists and
\[
 S(b):=p(b)-bp'(b)=E s(bX_Q)-b^2a^2/4,\qquad
 a=E\operatorname{sech}^2(bX_Q).
\]
The upper estimate needs only the left inequality.

## Shape of the terminal field distribution

[증명] For every nondecreasing step \(0\le\gamma\le b\) on \([0,Q]\) with \(Q>0\), the field \(X_Q\) has density \(\rho(x)\) such that \(\rho(x)/\cosh(bx)\) is even and log-concave. To see this, partition the time interval at its jumps, write \(0=t_0<\cdots<t_k=Q\) and \(c_j=\gamma|_{(t_{j-1},t_j)}\). The drifted transition kernel on step \(j\) is
\[
  G_{t_j-t_{j-1}}(x_j-x_{j-1})
  \exp\{c_j[\Phi(t_j,x_j)-\Phi(t_{j-1},x_{j-1})]\}.
\]
Here \(G_v\) is the centered Gaussian density of variance \(v\), \(x_0=0\). This is the heat-kernel transform obtained from the constant-mass recursion, including \(c_j=0\) by continuity. Multiply across all steps. Besides a constant and the terminal term \(\exp(c_k f_b(x_k))\), the integrand is the product of the Gaussian transition densities and
\[
 \prod_{j=1}^{k-1}\exp\{-(c_{j+1}-c_j)\Phi(t_j,x_j)\}.
\]
Every \(\Phi(t_j,\cdot)\) is even and convex by the Gaussian log-Laplace recursion and Hölder's inequality. Thus this remaining product is jointly log-concave and invariant under simultaneous sign reversal. Its marginal in \(x_k\) is even and log-concave. Dividing the terminal factor by \(\cosh(bx_k)\) adds the nonpositive multiple \((c_k/b-1)\log\cosh(bx_k)\) to the logarithm, apart from a constant. This proves the claim. [Prékopa, Theorem 6](https://rutcor.rutgers.edu/Prekopa/pdf/SCIENT2.pdf#page=8)

For an elementary proof of the needed monotonicity, remove the terminal factor from the step density. Starting with a Gaussian kernel centered at zero, apply consecutively multiplication by the even decreasing functions \(\exp[-(c_{j+1}-c_j)\Phi(t_j,\cdot)]\) and convolution with the centered Gaussian kernel of the following step. Each operation preserves even decrease. For convolution this follows from layer cake since convolutions of indicators of centered intervals equal intersection lengths that decrease with the distance between their centers. Multiplying by the remaining power \(\cosh^{c_k/b-1}(bx)\) preserves this property.

Let \(u=b|X_Q|\). Its positive density is proportional to \(\cosh u\,w(u)\) with nonincreasing \(w\ge0\). The function \(r(u)=s(u)\cosh^2u\) increases on \([0,\infty)\). In fact write \(m=\tanh u\), \(h(m)=s(\operatorname{atanh}m)\). The derivative of \(h(m)/(1-m^2)\) has numerator \(N(m)=2m h(m)-(1-m^2)\operatorname{atanh}m\). Its derivative is \(2h(m)-1\), strictly decreasing from \(2\log2-1>0\) to \(-1\). Both endpoint limits of \(N\) vanish, hence \(N\ge0\). Under the probability density proportional to \(\operatorname{sech}u\) on the positive half-line, \(r\) and \(w\) have nonpositive covariance, by taking two independent copies and multiplying oppositely ordered differences. Also
\[
 \int_0^\infty s(u)\cosh u\,du
 =\int_0^\infty u\sinh u\,\operatorname{sech}^2u\,du
 =\int_0^\infty\operatorname{sech}u\,du.
\]
The two integrations by parts use \(s'(u)=-u\operatorname{sech}^2u\) and the exponential decay of the boundary terms. This proves
\[
 E s(bX_Q)\le E\operatorname{sech}^2(bX_Q).
\]

For a general \(\gamma\), approximate by bounded nondecreasing step functions in \(L^1[0,Q]\), keeping the same terminal \(f_b\) and fixed \(Q\). The PDE estimates in the preceding section imply uniform convergence of the gradients and convergence of the endpoint diffusions in probability. Both endpoint observables in the inequality are bounded and continuous. This proves the required inequality for the limiting measure without any differentiability assumption on its cumulative distribution. At \(Q=0\) it reduces to \(\log2\le1\).

An additional consequence of the same ordering is \(E\operatorname{sech}^4(bX_Q)\ge a/2\). Indeed \(\operatorname{sech}^2u\) and \(w(u)\) are both decreasing under the reference density proportional to \(\operatorname{sech}u\). The ratio of the reference integrals \(\int_0^\infty\operatorname{sech}^3u\,du/\int_0^\infty\operatorname{sech}u\,du\) equals \(1/2\) by integration by parts. At \(Q=0\) the assertion also holds, and the bounded observables allow step approximation as above. The support derivative inequality and the martingale differential of \(\Phi_x(q,X_q)\) give
\[
 b^2 E\operatorname{sech}^4(bX_Q)=\Gamma'(Q)\le1.
\]
The factor \(b^2\) comes from the spatial second derivative of \(f_b\). Consequently \(1-Q\le2/b^2\). Only the support identity is needed for the shell bound. [Auffinger and Chen, Proposition 3 and Theorem 5](https://arxiv.org/pdf/1303.3573)

## Entropy and shell

[증명] The preceding results give
\[
 S(b)\le a-b^2a^2/4\le 1/b^2.
\]
Since \(p(t)/t\to P\) and \((p(t)/t)'=-S(t)/t^2\), integration from \(b\) to infinity gives \(p(b)-bP\le1/(3b^2)\). Gaussian concentration for \(\log Z_n(b)/n\), with squared Lipschitz constant at most \(b^2/(2n)\), and the deterministic shell inequality give the upper \(bd+1/(3b^2)\). Take \(b=(2/(3d))^{1/3}\). All assertions use the true limiting ground energy. A decimal upper bound on \(P\) must itself be certified before substituting that decimal into \(d=P-e\).

[구간산술 인증] At two fixed energies the finite-step trials are stronger. Independent mesh/outward-rounding evaluations appear in [point-bounds.csv](point-bounds.csv). The limiting log counts per spin are below 0.025540003434 at 0.760 and below 0.013549071800 at 0.762. The trials apply to the whole shell and therefore to its stable subset. [pointwise calculation](POINTS.md)

[수치만] Pankov equations (13) and (14) give the endpoint entropy and susceptibility expressions in the low-temperature scaling normalization. His numerical calculation gives \(b^2 S\approx0.7210\pm0.0002\) and \(b^2(1-Q)\approx1.592\pm0.002\). The bounds here do not determine the low-temperature leading coefficient or the stable count. [Pankov, equations (13) and (14), page 3](https://arxiv.org/pdf/cond-mat/0512253#page=3)
