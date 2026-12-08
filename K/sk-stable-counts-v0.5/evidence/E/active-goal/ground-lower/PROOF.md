# Which energies do weak-field ground states sample?

[증명] Let \(H(x)=\sum_{i<j}g_{ij}x_ix_j/\sqrt n\) denote the zero-field SK Hamiltonian and \(P=\lim n^{-1}\max H\). Let \(g_i\) be independent standard normal site fields, independent of the bonds. Write
\[
 F(a)=\lim_{n\to\infty}n^{-1}\max_x\{H(x)+a\sum_i g_i x_i\},\qquad a>0 .
\]
If \(x^a\) maximizes the tilted energy, its **untilted** energy per spin converges in probability to
\[
 e(a)=F(a)-aF'(a).
\]
The continuous nonincreasing function \(e(a)\) attains every number in \((0,P)\), and \(P-e(a)\asymp a^2\) as \(a\downarrow0\). Nevertheless, for every fixed \(a>0\), there are constants \(\epsilon_a,c_a>0\) such that, with failure probability exponentially small in \(n\), **every** configuration within \(\epsilon_a n\) of the tilted maximum has at least \(c_a n\) strictly negative untilted local fields. Thus this variational energy sampling alone supplies no existence or count lower for exactly stable states at any prescribed interior energy. For any deterministic \(a_n\to0\) the original energy of the tilted optimizer instead tends to \(P\), by the elementary comparison \(0\le\max H-H(x^{a_n})\le2a_n\sum|g_i|\).

## Exact parameterization of the original energy

[증명] Sellke's random-field Parisi formula gives \(F(a)=\inf_\gamma[E Q_\gamma(aZ)-c(\gamma)]\) with a common trial class, where \(Q_\gamma\) is even, convex and 1-Lipschitz. The Lipschitz bound follows by translating the terminal condition. Convexity follows for bounded step trials by the Gaussian heat/log-Laplace recursion and Hölder, then by continuity. In particular the curvature measure of \(Q_\gamma\) is nonnegative with mass at most two. For \(a>0\), differentiating after Gaussian smoothing gives
\[
 0\le\frac{d^2}{da^2}E Q_\gamma(aZ)
 =\int (x/a)^2\varphi(x/a)\,Q_\gamma''(dx)/a
 \le 2\sup_z z^2\varphi(z)/a.
\]
This identity follows also by smoothing \(Q_\gamma\) and passing the bound to the curvature measure. Thus on every positive compact interval the trial functions have one common semiconcavity constant. Their infimum is semiconcave: subtract the common quadratic and take an infimum of concave functions. It is also convex because the finite-system sample maxima are convex. Therefore \(F\) is differentiable with locally Lipschitz derivative. Convexity sandwiches \(n^{-1}g\cdot x^a\) between the two sample secant slopes at \(a\pm h\). Take fixed \(h>0\), use convergence of all three normalized maxima, then send \(h\to0\). This yields convergence to \(F'(a)\). Absolute continuity of the derivative on compact subintervals gives \(e'(a)=-aF''(a)\le0\) almost everywhere. [Sellke, Theorem 1 and (1.2)](https://arxiv.org/pdf/2105.03506#page=4)

The squared increment of the tilted Gaussian process divided by \(n\) at two spins of overlap \(R\) is \((1-R)(1+R+2a^2)\). Comparison with \(\sqrt{1+a^2}\, H\) below and \(\sqrt{1+a^2}\sum g_i x_i\) above gives
\[
 P\sqrt{1+a^2}\le F(a)\le\sqrt{1+a^2}\,E|Z|.
\]
Choosing \(x_i=\operatorname{sign}g_i\) gives \(F(a)\ge aE|Z|\). The zero-field minimizing Parisi trial independently gives \(F(a)\le P+a^2/2\). Thus \(A(a)=F(a)-P\) lies between \(c a^2\) and \(a^2/2\) for \(a\le1\), with \(c=P/(1+\sqrt2)>0\). For any fixed \(0<r<\min(2c,1)\), convexity gives
\[
 aF'(a)-A(a)\ge [rA(a)-A(ra)]/(1-r)\ge (rc-r^2/2)a^2/(1-r).
\]
A secant at \(2a\) gives the matching \(O(a^2)\) upper. As \(a\to\infty\) the bounds give \(F(a)=a E|Z|+O(1/a)\); secants at \(a/2,2a\) imply \(F'(a)=E|Z|+O(1/a^2)\) and \(e(a)\to0\). This proves the stated surjectivity with no claim of strict monotonicity. [Chatterjee, Theorem 1.2](https://arxiv.org/pdf/math/0510424#page=1) · [Zero-field trial](../ground-entropy/PROOF.md)

## A vanishing entropy bound for tilted near-maximizers

[증명] We use both Gaussian and logistic site fields below. Write each site field \(X_i+Y_i\) as the sum of independent iid labels and smoothing fields, with \(Y_i\) having density bounded by \(B\), and all site variables having an exponential moment of their absolute value. A continuous density ensures that branch scores have no ties almost surely; otherwise impose a deterministic order. For each fixed \(\theta>0\) there is \(\epsilon>0\) such that the number of states within \(\epsilon n\) of the tilted maximum is at most \(e^{\theta n}\) except with probability \(e^{-c n}\).

Here are details that are uniform in the fixed external interactions when taking the expectation over \(Y\). For a deterministic environment, let \(K\) denote the tilted energy on the cube. With independent logistic \(L_i\) of variance \(\pi^2/12\), per-site binary log-sum perturbation gives \(\log\sum e^{bK}/b\le E_L\max_x(K(x)+\sum L_ix_i/b)\). Replace the independent noises one coordinate at a time. Holding all other site variables fixed, the optimum as a function of external coordinate \(u\) is \(\max(A+u,C-u)\); it has curvature measure of total mass two. After averaging over \(Y_i\) its derivative is \(2B\)-Lipschitz. The extra expected gain from centered \(L_i/b\) is therefore at most \(B E L^2/b^2\). This yields
\[
 E\left[\frac{\log\sum_xe^{bK(x)}}{bn}-\frac{\max_xK(x)}n\right]\le B E L^2/b^2 .
\]
For fixed \(b\), both normalized energies concentrate exponentially about their means at fixed positive deviations. Conditional on the fields each is a Lipschitz function of the standard Gaussian bonds, with unnormalized squared constant at most \(n/2\). The conditional expectation as a function of independent fields is separately 1-Lipschitz per site. Each field-exposure martingale difference is centered and bounded in absolute value by \(|X_i+Y_i|+E|X_i+Y_i|\), using an independent replacement and the same-site Lipschitz property. Exponential moments bound its conditional mgf by \(e^{C t^2}\) for all sufficiently small \(|t|\), by expansion at zero. The martingale Chernoff bound supplies the stated concentration. Now take \(b\) large enough that \(B E L^2/b<\theta/4\), and choose \(b\epsilon<\theta/4\). Removing the Boltzmann weights of all near-maximizers proves the assertion. Later only this single global entropy event is required. [Binary perturbation inequality](../ground-entropy/PROOF.md)

## Pins and independent row noise

[증명] For the Gaussian tilt take independent centered Gaussian \(X,Y\) each of variance \(a^2/2\), and denote the standard deviation of \(Y\) by \(a_0>0\). Another allowed case is the logistic tilt \(aL\) with any fixed \(a>0\). Its characteristic function has the exact product
\[
 E e^{it aL}=\frac{\pi at/2}{\sinh(\pi at/2)}
 =\prod_{j\ge1}(1+a^2t^2/(4j^2))^{-1}.
\]
Use the independent series of centered Laplace variables with scales \(a/(2j)\). It converges in \(L^2\), its characteristic function is the one above by the Euler product for sine, and each of its two parts below has an absolute exponential moment. Take \(Y\) to be the term with \(j=1\), \(X\) the sum over \(j\ge2\). Then \(X\) has strictly positive unbounded upper tail, and \(Y\) has a positive density satisfying \(|\log f_Y(z)-\log f_Y(y)|\le M|z-y|\), \(M=2/a\). The ensuing argument also applies to such smoothings with general labels having unbounded positive support and an exponential moment.

Choose a large fixed threshold \(T\) (chosen below) and define \(S=\{i:X_i>T\}\), \(k=|S|\), \(\alpha=\Pr(X_i>T)>0\), \(u=k/n\). With exponentially high probability \(\alpha n/2\le k\le 2\alpha n\). Thresholds can be arbitrarily large while \(\alpha\) remains fixed positive as \(n\to\infty\). Write \(J_{ij}=g_{ij}/\sqrt n\), \(J_{ii}=0\). Conditional on the chosen set, its internal operator norm is at most \(8\sqrt{k/n}\) except with probability exponentially small in \(k\). For a fixed unit vector \(z\), \(z^tJ_{SS}z\) is centered Gaussian of variance at most \(2/n\). A sphere \(1/4\)-net of size \(9^k\) and the bound of twice the maximum on the net prove the norm bound. Choose \(2\alpha\le1/256\). Thus for any signs \(s\in\{\pm1\}^S\) at least \(3k/4\) of their pinned internal fields \(s_i(J_{SS}s)_i\) have absolute value at most one, simultaneously for all patterns.

For a *fixed* pinned pattern \(s\), the free scores on \(S^c\) depend on the cross bonds exclusively through \(\omega_j=\sum_{i\in S}s_iJ_{ij}\), appearing in the effective fields \(X_j+b_j\) with \(b_j=Y_j+\omega_j\). Conditional on all labels, pinned fields, internal blocks and these effective free fields, an ordered list of the highest scoring free configurations is determined. Constant terms on the pins do not affect this list. For any selected member \(t\) its original aligned pinned cross-field vector
\[
 \left(s_i\sum_{j\notin S}J_{ij}t_j\right)_{i\in S}
 =\bar B\mathbf1+\sqrt{1-u}\,(G_i-\bar G)_{i\in S},\qquad
 \bar B=k^{-1}\sum_{j\notin S}t_j\omega_j ,
\]
has this conditional representation after also exposing \(\omega_j\), with iid standard \(G_i\). This follows by orthogonal Gaussian projection of each column in the pinned \(s\)-gauge onto the constant vector and its complement. The representation may be used separately for each member of the list, without independence between members.

For the logistic decomposition, condition on all \(b_j\) but do not expose \(\omega_j\) yet. Its posterior at one site is proportional to \(e^{-z^2/(2u)} f_Y(b_j-z)\); sites remain independent. For each real \(h\), completing the Gaussian square gives
\[
 E[e^{h\omega_j}\mid b_j]\le e^{u h^2/2+M u|h|}.
\]
Consequently \(\Pr(\bar B>M+4\mid(b_j),t)\le e^{-8k}\) by applying Chernoff to the signed sum of the Gaussian columns along the fixed list member. This is uniform in the free data. In the Gaussian case, when \(u\le a_0^2\), each \(b_j\) has normal variance \(a_0^2+u\le2a_0^2\). Its posterior \(\omega_j\) is normal with mean \(u b_j/(a_0^2+u)\) and variance at most \(u\). Except with probability \(e^{-c n}\) for fixed \(s\), \(\sum_{j\notin S}|b_j|\le 3na_0\), by ordinary Gaussian concentration with an absolute constant \(c>0\). On this event the conditional signed mean of \(\bar B\) is at most \(3/a_0\) for every list member, and its conditional variance is at most \(1/k\). Thus here take \(K=3/a_0+4\), and in the logistic case take \(K=M+4\). In either case \(K\) can be fixed before choosing \(\rho,T\) below. Pin selection uses only \(X\), so there is no hidden truncation of the Gaussian or Laplace smoothing fields on the free sites.

If \(\bar B\le K\) and \(|\bar G|\le1\), any moderate-internal-field pinned site with \(G_i< -\sqrt2(K+3)\) has original total aligned field less than \(-1\), since \(1/2\le1-u\le1\). Let \(p=\Phi(-\sqrt2(K+3))>0\). The lower binomial tail on at least \(3k/4\) moderate sites gives at least \(pk/4\) such violations except with probability \(e^{-3pk/32}\). The exclusion \(|\bar G|>1\) costs at most \(2e^{-k/2}\) independently of any need to know its correlation with the binomial count. These estimates are uniform over the free data subject to the displayed restrictions, and do not require conditioning on the actual globally optimizing sign pattern.

## Controlling the pattern and score lists

[증명] Choose \(0<\rho<1/2\) so that its binary entropy satisfies \(H_2(\rho)<p/128\), and then choose \(K_y\) so large that, for every \(D\subset S\) of size \(d\ge\rho k\),
\[
 \sum_{i\in D}Y_i\ge -K_y d
\]
simultaneously except with probability \(O(e^{-\rho k})\). Indeed the negative exponential moment of \(Y\), Markov and \(\binom{k}{d}\le(e/\rho)^d\) give this for a suitable finite \(K_y\). Choose \(C\) with \(C^2/2>\log(e/\rho)+2\), and take \(T>K_y+2C\) so large that \(2\alpha\le1/256\) and additionally \(2\alpha\le a_0^2\) in the Gaussian case. The external field sum on any such \(D\) now exceeds \(2Cd\).

For each pinned pattern \(s\) let \(F_s\) be its maximal score over free spins, omitting the site-field terms on the pins. Let \(+\) be the all-plus pinned pattern and let \(D\) be the pins on which \(s\) is negative. Conditional on all other bonds and all site fields, resampling only the bonds crossing \((D,D^c)\), flipping the signs of those bonds exchanges the distributions of \(F_s,F_+\). Their difference has mean zero and is \(2\sqrt d\)-Lipschitz in these standard Gaussian variables, because each relevant configuration has \(d(n-d)\) crossing bonds of coefficient magnitude \(1/\sqrt n\). Hence \(\Pr(F_s-F_+\ge2Cd)\le e^{-C^2 d/2}\). A union over patterns with \(d\ge\rho k\) gives total failure \(O(e^{-\rho k})\). On the retained event these patterns lie at least \(2C\rho k\) below the global tilted optimum after restoring the pinned site-fields. Therefore only \(\sum_{j\le\rho k}\binom{k}{j}\le e^{kH_2(\rho)}\) pinned patterns can have an \(\epsilon n\)-near-maximizer, provided \(\epsilon<C\rho\alpha/2\).

Choose \(0<\theta<p\alpha/1000\), then \(\epsilon>0\) sufficiently small to satisfy both the preceding inequality and the global near-maximizer entropy bound. In each of the allowed patterns take only its top \(\lceil e^{\theta n}\rceil\) free configurations. A global \(\epsilon n\)-near-maximizer lies on this list unless there are more than \(e^{\theta n}\) global near-maximizers: all higher-scoring configurations *of that same pattern* would be global near-maximizers too. This is how the one entropy event suffices, despite the dependence of the lists and the hidden Gaussian residuals across different patterns. For each pattern the list depends only on the conditioning data above. The union of its individual conditional residual failures has probability at most its size times \(e^{-8k}+2e^{-k/2}+e^{-3pk/32}\). Union over the near-plus patterns still gives \(e^{-c k}\), since \(k\ge\alpha n/2\). The Gaussian common-mean exceptional event \(e^{-c n}\) can be summed over these patterns alone (it is shared by all members of that pattern); its concentration exponent at threshold \(3na_0\) is at least an absolute constant, whereas \(H_2(\rho)k/n<1/128\). The norm and field-sum exceptions and the global entropy exception are each discarded once. We have thus proved, with failure probability \(e^{-c'n}\), that every tilted \(\epsilon n\)-near-maximum has at least \(p\alpha n/8\) original aligned fields below \(-1\). All constants may depend very strongly on the external-field strength, which is held fixed as \(n\to\infty\).

## Consequences and the remaining lower-bound question

[증명] Let \(S(J)\) be all one-flip-stable states for the original bonds. The above argument gives, under both field laws,
\[
 \max_{x\in S(J)}(H(x)+h\cdot x)\le\max_x(H(x)+h\cdot x)-\epsilon n
\]
with exponentially high joint probability. For the Gaussian law this separates the tuned sampler from the original stable set at each fixed energy \(e(a)\). For the logistic law \(h_i=L_i/\beta\) it gives a stable-only upper on the weighted count. Binary perturb-and-MAP on the subset \(S(J)\) (allow score \(-\infty\) outside by monotone approximation) and the joint gap yield
\[
 \limsup_n n^{-1}E\log\sum_{x\in S(J)}e^{\beta H(x)}
 \le \beta\,[\mathrm{GS}(L/\beta)-\epsilon_\beta] .
\]
For a probability version of the shell upper, apply conditional Markov to the exponentially rare failure probability and use concentration of the full perturbed maximum about its limit; conditional expectations of that maximum concentrate in the Gaussian bonds by Lipschitzness. There is no explicit useful numerical \(\epsilon_\beta\) here. The separate block bound has explicit constants. [Stable Gibbs estimate](../endpoint/BLOCK.md) · [Zero-field entropy bounds](../ground-entropy/AUDIT.md)

[증명] An upper restriction on a random-field maximum does not count states in an original energy shell from below. Sending the perturbation to zero after the thermodynamic limit tunes the untilted energy to the endpoint. Holding the perturbation fixed tunes its energy but generically produces extensively many original instabilities. Running zero-field ascent from such seeds terminates at a stable state with larger energy; neither its final energy nor the multiplicity of the resulting basins is controlled here. In particular this argument yields no positive stable lower near \(P\) beyond the certified constructions in the main comparison. Equilibrium avalanche work studies small changes of the magnetic field, and hysteresis work studies single-flip relaxation during a field sweep; these different sampling laws do not supply the missing basin estimate in this argument. [Le Doussal, Müller and Wiese](https://arxiv.org/abs/1110.2011) · [Pázmándi, Zaránd and Zimányi](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.83.1034)
