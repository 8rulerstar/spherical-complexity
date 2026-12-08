# Strict entropy loss from stability at every interior energy

[증명] For the hollow Gaussian SK model let \(P\) be its limiting ground depth, let \(\bar s(e)\) be its local upper stable-count exponent, and let \(\chi(e)\) be the **unrestricted** local count exponent at the same energy. For every \(0<e<P\), \(\chi(e)\) exists and \(\bar s(e)<\chi(e)\). On \(e_c<e<P\) one explicit version is
\[
 \chi(e)-\bar s(e)\ \ge\
 \min\!\left\{(\log2)(1-e/P),\
 \tfrac9{10}\exp\!\left[-24-12(3/2)^{2/3}(P-e)^{-1/3}\right]\right\}.
\]
Either count uses \(\log(1+Y)\) per site. The thermodynamic limit precedes shrinking the open energy window. The same comparisons apply in probability and for the expected normalized logarithm. The small explicit debit is measured against the *exact same-energy entropy of the cube*. The three deeper point estimates use sharper field and pressure information and are given in [the numerical theorem](PROOF.md).

## Quantitative counting for a fixed matrix

[증명] Use any sequence of symmetric hollow matrices with \(\|A\|\le K\) and \(\max_{ij}|A_{ij}|\to0\). These two conditions hold on typical disorder sets in Gaussian SK with \(K=2.01\). Let \(H(x)=x^\top Ax/2\), \(h_i=x_i(Ax)_i\). For a stable seed of energy close to \(e>0\), \(h_i\ge0\), its mean is \(2H(x)/n\ge m_0>0\) and its second moment is at most \(K^2\). Therefore at least \(\theta n\) entries belong to \([a,b]\) whenever
\[
             a+K^2/b+b\theta <m_0.
\]
Indeed the contribution from entries below \(a\) is at most \(a\), the contribution above \(b\) is at most \(K^2/b\), and each of the remaining entries is at most \(b\). One can choose positive \(a,\theta\) and finite \(b\) at any fixed \(e>0\). Throughout the correlated range take \(m_0=1.30,\ a=.25,\ b=5,\ \theta=.04\).

[증명] Conditional on a uniform counted seed \(X\) in the window, select deterministically \(k=\lfloor\theta n\rfloor\) eligible sites \(W\), and flip each independently with probability \(p\), writing \(Y\) for the resulting configuration and \(S\) for the indicator of the flips. Hollowness and direct expansion give \(E H(Y)\ge E H(X)-2kp(b+Kp)\). Infer \(S_i=1\) when \(Y_i(AY)_i<-a/2\). Any decoder error requires the one-sided inequality \(X_i\sum_{j\in W} A_{ij}X_j S_j\ge a/4\). The deterministic drift of this sum can exceed \(a/8\) on at most \(64K^2\theta p^2 n/a^2\) coordinates, by the squared Euclidean norm bound on \(pAX_W\). For the others the independent centered summands have total variance at most \(pK^2\), maximum size at most \(\max|A_{ij}|\). At fixed \(p>0\), their probability of exceeding \(a/8\) has uniform limsup at most \(\exp[-a^2/(128pK^2)]\). For example, at a fixed \(\lambda=(a/8)/(pK^2)\) Taylor's inequality on the bounded summands gives total log moment at most \((1+o(1))\lambda^2pK^2/2\), uniformly in all choices of \(X,W,i\). No independence between \(W\) and the matrix is used.

[증명] Let \(\delta\) be the sum of these two upper bounds for the limiting mean fraction of decoder errors. The seed and flip vector can be recovered from \(Y,S\), so for \(N>0\) seeds
\[
 \log N+kH_2(p)
 \le \log Z_\beta-\beta E H(Y)+nH_2(\delta+o(1)),
 \qquad Z_\beta=\sum_y e^{\beta H(y)} .
\]
This follows because \(H(S\mid Y)\) is bounded by the entropy sum of its bitwise decoder errors, at most \(nH_2(\delta+o(1))\) if \(\delta<1/2\). Writing \(\mathcal H\) for Shannon entropy, the Gibbs inequality gives \(\mathcal H(Y)\le\log Z_\beta-\beta E[H(Y)]\). Thus the finite-temperature complexity debit in the shrinking-window limit is at least
\[
          \theta [H_2(p)-2\beta p(b+Kp)]-H_2(\delta).
\]
For fixed \(\beta,a,b,\theta,K\) and \(p\downarrow0\) its leading term is \(\theta p\log(1/p)\); the error-entropy term is \(O(p^2\log(1/p))\). A strictly positive debit follows for any \(e>0,\beta<\infty\).

[증명] On the specified correlated interval choose \(p=\exp(-24-12\beta)\). Put \(s=\log(1/p)\ge24\). Then \(a^2/(128K^2)\ge 2s e^{-s}\) since the right side decreases beyond 24. Thus the centered error is at most \(p^2\) and \(\delta<168p^2\). Using \(H_2(x)\le x(1+\log(1/x))\), one gets \(H_2(\delta)\le168p^2(1+2s)\). Since \(168e^{-s}(1+2s)<.000001\), and \(2(b+Kp)<12\), the displayed debit exceeds \(.9p\). These claims also follow by the exact-endpoint inequalities checked in [the arithmetic test](all_depths.py). Empty windows are accounted for by taking the maximum with zero in a \(\log(1+N)\) upper.

## Comparing with the thermodynamic microcanonical entropy

[증명] Write \(p_{\rm SK}(\beta)=\lim n^{-1}\log Z_\beta\) with counting measure on spins. Standard concentration gives the pressure limit in probability (the Gaussian Lipschitz constant of the normalized log partition is \(O(\beta/\sqrt n)\)). It is differentiable at all positive \(\beta\), by Panchenko's Theorem 1, specializing to the pure two-spin coefficient \(\beta/\sqrt2\) in his convention. The independent common diagonal term of the ordered-pair version is negligible per site. Jensen in the uniform spin measure and the annealed Gaussian partition upper give \(\log2\le p_{\rm SK}(\beta)\le\log2+\beta^2/4\). Hence \(p_{\rm SK}'(0+)=0\). Also \(\beta P\le p_{\rm SK}(\beta)\le\beta P+\log2\), so the limiting derivative at infinity equals \(P\) by convexity. Monotonicity and the intermediate value property of derivatives give some finite \(\beta_e>0\) with \(p'_{\rm SK}(\beta_e)=e\) for any interior \(0<e<P\). [Differentiability, Theorem 1](https://arxiv.org/pdf/0709.1514) · [Limiting SK pressure, Theorem 1](https://arxiv.org/pdf/1112.4409)

[증명] For any fixed window radius \(r>0\), the Gibbs mass at \(\beta_e\) outside the energy window is exponentially small with high probability. For the upper tail apply positive \(t\) to the energy; its per-site log probability is bounded by \(p_n(\beta_e+t)-p_n(\beta_e)-t(e+r)\). Its limit is negative for sufficiently small fixed \(t>0\) by differentiability. The lower tail uses \(-t\). On the window each Gibbs weight before normalization lies between \(\exp[n\beta_e(e-r)]\) and \(\exp[n\beta_e(e+r)]\). Squeezing and then sending \(r\) to zero proves
\[
 \chi(e)=p_{\rm SK}(\beta_e)-\beta_e e
       =\inf_{\beta\ge0}\{p_{\rm SK}(\beta)-\beta e\}.
\]
This is positive since \(p_{\rm SK}(\beta)\ge\max(\log2,\beta P)\) yields \(\chi(e)\ge(\log2)(1-e/P)\). Applied at \(\beta_e\), the seed bound and this positivity imply a strict gap, even allowing empty stable windows.

[증명] For \(t=P-e>0\), the [low-temperature inequality](../ground-lower/LOW_T.md) yields \(\chi(e)\le(3t/2)^{2/3}\) by testing an appropriate finite \(\beta\). On the other hand \(\chi(e)=p_{\rm SK}(\beta_e)-\beta_e e\ge\beta_e t\). Therefore \(\beta_e\le(3/2)^{2/3}t^{-1/3}\). The quantitative gap follows. Only this last explicit dependence on \(P-e\) uses the low-temperature inequality. The strict gap on each compact interior interval follows already from the differentiable pressure, finite-temperature decoding and the deterministic field-mass bound. It does not determine the stable-count exponent at a fixed depth.
