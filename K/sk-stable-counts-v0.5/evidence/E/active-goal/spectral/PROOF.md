# A spectral upper bound from the orientation of the conditioned row

[증명] Use the hollow Gaussian SK cube with edge variance \(1/n\), margin zero and depth \(e_x=x^{\mathsf T}Bx/(2n)\). Let \(\overline s(e)\) denote the local upper exponent of \(\mathbb E\log(1+Z)\), with \(n\to\infty\) followed by the depth window shrinking to \(e\). The bound also holds in probability with any positive slack. Write \(m=2e,\ k=2-m>0\). Choose \(t+\phi(t)/\Phi(t)=m\) and let \(\nu_t\) be the law of a \(N(t,1)\) variable conditioned to be nonnegative. Its variance is \(V=1-m\phi(t)/\Phi(t)\). Write \(\Sigma(e)\) for the annealed rate, \(D=V-k\), and \(J(e)\) for the hard variance-cap rate at \(v=k\).

[증명] For \(H\sim\nu_t\) define
\[
 K_e(v)=\sup_{\lambda\in\mathbb R,\;\gamma<1/2}
 \{\lambda m+\gamma(m^2+v)-\log\mathbb E\exp(\lambda H+\gamma H^2)\}.
\]
Write \(u_c(v)=\max(0,\min(1,v/k-1))\) and
\[
 f(u)=\frac{\log(1+u)-u+u^2/2}{2},\qquad
 U(e)=\Sigma(e)-\inf_{v\ge0}\{K_e(v)+f(u_c(v))\}.
\]
Then \(\overline s(e)\le\max\{0,U(e)\}\). Optimizing over \(v\) includes the cost of deviations of the local-field law. Replacing the cost for \(v\ge2k\) by \(f(1)\) suffices at the tabulated energies.

## Conditional GOE estimate

[증명] Couple the hollow matrix \(B\) to \(M=B+\operatorname{diag}(d)\) with independent \(d_i\sim N(0,2/n)\). At fixed \(a>0\), \(\max|d_i|\le a\) with probability tending to one. Every hollow-stable configuration then has GOE field at least \(-a\) sitewise and its GOE depth differs by at most \(a/2\). A probability upper bound for the relaxed count therefore transfers to the hollow count. The transfer uses typical events only. Boundedness of \(n^{-1}\log(1+Z)\) transfers the probability upper bound to the mean.

[증명] Use the GOE event \(T\) where the spectral support lies in \([-2-\eta,2+\eta]\) and the empirical spectral distribution is within \(o(1)\) of the semicircle law in a weak metric. A deterministic tolerance tending slowly to zero gives \(\mathbb P(T)\to1\) for fixed \(\eta>0\). Sign conjugation preserves \(T\). After conjugating a specified spin to \(\mathbf1\), write \(h=M\mathbf1\), \(\bar h=n^{-1}\sum h_i\), \(v=n^{-1}\sum(h_i-\bar h)^2\). In a basis starting with \(n^{-1/2}\mathbf1\), the matrix is
\[
 \begin{pmatrix}\bar h&w^{\mathsf T}\\w&G\end{pmatrix},
 \qquad \|w\|^2=v .
\]
The GOE block \(G\) is independent of \(h\). By interlacing, \(T\) forces the same spectral support and weak bulk limit on \(G\). Conditional on its eigenvalues the basis is Haar orthogonal independently of \(h\). At \(L=2+2\eta\), the Schur complement on \(T\) requires
\[
 \sum_i \frac{g_i^2}{\sum_j g_j^2}\frac{1}{L-\xi_i}
 \le \frac{L-\bar h}{v}=b_\eta ,
\]
where \(\xi_i\) are the eigenvalues of \(G\), and \(g_i\) are independent standard Gaussians in this angular probability. For \(v=0\) the test has cost zero. [GOE block in the pinned manuscript](../../sources/sk-stable-counts-v0.3.3.tex) · [Anderson, Guionnet and Zeitouni, Theorems 2.1.1 and 2.1.22](https://www.wisdom.weizmann.ac.il/~zeitouni/cupbook.pdf)

[증명] For \(y\ge0\), take the Gaussian exponential-moment parameter \(z=y/(1+y b_\eta)\). The factors \(1+z((L-\xi_i)^{-1}-b_\eta)\) are positive for \(\bar h\) near \(m<2\). Independent Gaussian integration bounds the negative log angular probability per site below by
\[
 \frac{1}{2n}\sum_{i=1}^{n-1}\log(1+y/(L-\xi_i))
 -\frac{n-1}{2n}\log(1+y b_\eta).
\]
At fixed \(\eta,y\) the statistic is bounded and continuous on the allowed support. Its normalized sum converges uniformly on the required bulk event to its semicircle integral. Take \(\bar h\to m\) and \(\eta\downarrow0\). For a target \(v>0\) the resulting cost is at least
\[
 \sup_{y\ge0}\frac12\left[
 \int\log(1+y/(2-x))\,\rho_{\rm sc}(dx)-\log(1+yk/v)\right].
\]
Convergence of the edge integral follows by monotone convergence and integrability. Set \(b=k/v\). For \(1/2<b<1\) the stationary equation is \(m_{\rm sc}(2+y)= b/(1+yb)\), where \(m_{\rm sc}(L)=(L-\sqrt{L^2-4})/2\). Substitution gives the unique positive solution \(m_{\rm sc}(2+y)=2-1/b\), \(y=(1-b)^2/[b(2b-1)]\). The derivative in \(y\) is positive at zero and negative for large \(y\), so the point gives the supremum. Its \(b\)-derivative is \(-(1-b)^2/(2b^3)\), and the cost vanishes at \(b=1\). Integrating gives \(f(v/k-1)\). For \(v\ge2k\), monotonicity in \(v\) gives the endpoint cost \(f(1)\) by a limit of finite tests. For \(v\le k\) choose \(y=0\). Each estimate applies locally uniformly from below using a fixed finite test within any positive slack.

## Incorporating the field distribution

[증명] The GOE row vector has covariance \(I+\mathbf1\mathbf1^{\mathsf T}/n\), determinant 2 and inverse \(I-\mathbf1\mathbf1^{\mathsf T}/(2n)\). At margin \(-a\) replace \(h\) by \(h'=h+a\mathbf1\). On \(h'\ge0\) its density relative to \(\nu_t^{\otimes n}\) is \(2^{-1/2}\) times the exponential of
\[
 n\{\log(e^{t^2/2}\Phi(t))+(a-t)\bar h'
              -a^2/2+(\bar h'-a)^2/4\}.
\]
At \(\bar h'\to m,\ a\downarrow0\) its exponent per site plus \(\log2\) tends to \(\Sigma(e)\). Adding a constant to every field preserves \(v\). Under the product law, a Chernoff bound for \((h'_i,(h'_i)^2)\) gives a cost \(K_e(v)\) at mean \(m\) and second moment \(m^2+v\). On compact variance intervals choose finitely many neighborhoods, and in each use a fixed angular test and a fixed two-moment tilt within any positive tolerance of their lower rates at its center. The costs add since the angular bound is conditional on \(h\). Large variances can be discarded at arbitrarily large exponential cost using a fixed positive quadratic tilt below \(1/2\). Choose the finite tests at the limiting \(a=\eta=0\), then use continuity at sufficiently small positive tolerances. Take \(n\to\infty\) at fixed depth, diagonal and edge tolerances, then send these tolerances to zero. Summation over configurations and Markov's inequality on \(T\) prove the bound. Only the upper moment-deviation estimate is required, including for laws with rare large coordinates.

## The two boundary expansions

[증명] Near \(v=V\) the fixed-mean rate is analytic and
\[
 K_e(V+d)=d^2/(2\kappa)+O(d^3),\qquad
 \kappa=\operatorname{Var}(H^2)
           -\operatorname{Cov}(H^2,H)^2/V>0 .
\]
The Hessian of the log moment transform is the covariance of \((H,H^2)\). It is positive definite since a nonconstant quadratic cannot be constant on an interval. The inverse function theorem gives its analytic Legendre transform near the mean. The displayed coefficient is its Schur complement. \(V\) uniquely minimizes the nonnegative rate since the moment generating function exists in a neighborhood of zero. The exponential tail and lower semicontinuity of the rate (a supremum of continuous tilts) ensure that minimizers tend to \(V_c\) as \(D\downarrow0\). For small \(D>0\), strict convexity then puts the optimizer inside \((k,V)\). The derivative of the sum is negative at \(k\) and positive at \(V\). Since \(f'(u)=u^2/(2(1+u))\), the optimizer satisfies
\[
 v_*=V-\frac{\kappa D^2}{2k^3}+O(D^3).
\]
Taylor expansion gives the cost, keeping \(k=2-2e\) and \(\kappa\) at the current energy,
\[
 \Sigma-U=\frac{D^3}{6k^3}
 -\left(\frac1{8k^4}+\frac{\kappa}{8k^6}\right)D^4+O(D^5).
\]
The lower \(J\) uses \(v=k\) and pays \(D^2/(2\kappa)+O(D^3)\). For \(d=e-e_c\downarrow0\),
\[
 (14.40609703\ldots)d^3+O(d^4)
 \ \le\ \Sigma(e)-\overline s(e)
 \ \le\ (5.94466495\ldots)d^2+O(d^3).
\]
The right inequality uses the preceding typical lower bound from the cap. The cubic coefficient on the left is \(D'(e_c)^3/(6V_c^3)\) and describes the optimized angular upper bound. A gap remains between the two powers for the actual complexity. [Hard-cap derivation](../../lower/continuation.md) · [Existing spectral bound](../../../C/bound/METHODS.md)

## Scalar certificate and re-evaluation

[증명] For a trial \(0<u<1\) put \(r=k(1+u)\), \(g=-f'(u)/k\), \(a=1-2g\). For a real linear parameter \(p\), set
\[
 A(p,a,v)=\log(2\Phi(p/\sqrt a))-\tfrac12\log a
 +p^2/(2a)+m^2/4-pm-g(m^2+v).
\]
On \(v\le2k\), a convex supporting line of \(f((v/k-1)_+)\) and the two-moment entropy tilt bound the full optimized functional above by \(A(p,a,r)-f(u)\). Increasing this bound to \(\max\{A(p,a,r)-f(u),\Sigma-f(1)\}\) covers all variances. Conversely fix the same \(a\) and choose \(p\) so that the law on \(h\ge0\) proportional to \(\exp(ph-ah^2/2)\) has mean \(m\). If its variance is \(v'\), its rate is exactly the entropy at this tilt. Thus \(A(p,a,v')-f(u_c(v'))\) is a lower bound on \(U\), which measures the tightness of the scalar optimization.

[구간산술 인증] Directed enclosure widths for \(U\) at all eleven energies are below \(1.4\times10^{-24}\). At \(e=.70,.72,.74,.75\) the respective complexity upper bounds, rounded upward, are \(.100315954,.079429982,.055402745,.042002495\). The auxiliary spectral bounds printed by task C are \(.100590530,.080756648,.059073590,.047492377\). At \(.75\) the checker accepts \(U<.042003\) and rejects \(U<.042002\) using the same primal/dual enclosure. The coefficient test accepts a cubic coefficient above \(14.40609\) and rejects a threshold of \(14.40610\). [Directed results](bounds.csv) · [Sign controls](verify.log)

[수치만] A separate implementation integrates the row density on the positive half-line and the edge logarithm in semicircle-angle coordinates. It obtains a saddle by nested scalar root finding. Its answers agree within \(3\times10^{-14}\) with the directed functionals. Use Python with SciPy for the numerical replay. The directed checker uses Python decimal arithmetic and the interval Gaussian integration in E/field.

    python3 -B replay.py
    python3 -B verify.py

[증명] The GOE angular law and concentration of the semicircle bulk are classical. Gamboa and Rouault study the spectral measure seen from a specified vector and its reverse-entropy rate. Biroli and Guionnet treat eigenvalue and eigenvector deviations for deterministic rank-one GOE perturbations. Here the matrix is conditioned on a row-field profile and its angular cost and the profile's entropy both enter the bound. The comparison to C concerns its displayed trial values. [Gamboa and Rouault](https://arxiv.org/abs/0804.4322) · [Biroli and Guionnet](https://arxiv.org/abs/1904.01820)
