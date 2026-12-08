# A directed zero-temperature SK trial and absolute depth cutoffs

[증명] Under the hollow SK convention of this project, a nondecreasing step function \(\gamma\ge0\) with cells \([q_j,q_{j+1}]\) gives a ground-depth upper by applying
\[
 F_j(x)=\gamma_j^{-1}\log E\exp\{\gamma_j F_{j+1}(x+\sqrt{q_{j+1}-q_j}Z)\},
 \qquad F_{\rm end}(x)=|x|,
\]
and subtracting \(\sum_j\gamma_j(q_{j+1}^2-q_j^2)/4\) from \(F_0(0)\). The rational trial files specify masses and endpoints directly and the verifier checks admissibility. The zero-temperature variational theorem and Gaussian concentration of the finite-size maximum give zero typical count in a sufficiently narrow neighborhood of any depth exceeding a certified trial value. [Auffinger and Chen, Theorem 1](https://arxiv.org/pdf/1606.05335) · [Related numerical shape, Oppermann and Schmidt](https://arxiv.org/abs/cond-mat/0509700)

[증명] Every \(F_j\) is even, convex and 1-Lipschitz by the recursion, Hölder and monotonicity. If \(t_j=\sum_{k\ge j}\gamma_k(q_{k+1}-q_k)/2\), then \(F_j(x)\ge |x|+t_j\) by comparison with both affine terminal functions. At the innermost step the folded Gaussian integral is exact in terms of two Gaussian CDF values. At other steps store outward enclosures on equally spaced nonnegative nodes through \(R=5\). Outside \(R\) use the upper \(F_j(R)+|x|-R\) and lower \(|x|+t_j\). For noise \(G\) of variance \(v\) discard \(|G|>K h\) in a lower bound, and in the upper add
\[
 2\exp\{\gamma F_{j+1}(x)+\gamma^2 v/2\}\Phi((\gamma v-Kh)/\sqrt v)
\]
before taking log and dividing by \(\gamma\). Lipschitz continuity gives the displayed bound. The choice of the positive integer \(K\) only affects tightness.

[증명] On each noise cell \([jh,(j+1)h]\) the exponential of the previous potential is convex. It is bounded above by the chord of its two endpoint values and below by the extrapolation of the preceding secant at the left endpoint. For the negative noise cell reflect these statements around the evaluation point, using the previous secant in the direction of smaller absolute noise. Integrate each linear bound exactly against the Gaussian cell mass \(p_j\) and fractional moment \(w_j=\sqrt v[\phi(jh/\sqrt v)-\phi((j+1)h/\sqrt v)]/h-jp_j\). The upper uses the weights \(p_j-w_j,w_j\). The lower uses \(p_j+w_j,-w_j\) and accordingly uses an upper function bound for the subtracted term. Both cells at \(j=0\) are counted, up to their null common endpoint. The verifier rounds the positive coefficients and node exponentials to integers at scale \(10^{40}\) in the required direction. Polynomial multiplication over the integers evaluates all these finite convolutions exactly. Arb encloses the scalar Gaussian functions, final positive tail, logarithms and subtractions. The previous potential interval may be replaced by a ball containing both extrema. The lower secant can lose accuracy through successive upper-end subtractions. Only the upper endpoint is used for a statement about the ground depth.

[구간산술 인증] A 16-cell trial with \(h=1/1800\) gives \(P<.763168668\), which is below both .76317 and .7632. Applying the same evaluator to the same trial rejects a cutoff of .758. This rejection concerns the trial, not a lower bound on \(P\). The 11-cell chord calculation and a separate midpoint evaluation on that trial also give \(P<.7632\). At 22 cells the chord upper is .763168002 after rounding up. An independent complex-strip Fourier estimate on the same rational trial gives \(P<.763167018134\). A separate martingale variational construction gives \(P>.76307316\). The latter is a lower bound on the ground itself. [Fourier verifier output](../ground-lower/ground-fourier-22.log) · [Martingale control](../ground-lower/GROUND-FLOOR.md) [16-cell input](trial-16.csv) · [Directed output](cert16.log) · [Verifier](certify.py) · [Independent midpoint evaluation](../ground-lower/ground-midpoint-11.log)

[수치만] The trial proposals numerically invert the error-function shape of Oppermann and Schmidt, then adjust a grid and five coefficients by minimizing an approximate Gaussian recursion. Optimizing the trial class or assigning a numerical lower to the true ground energy is unnecessary for the directed upper. [Proposal code](propose.py) · [Trial evaluation](propose.log)

    python -B active-goal/ground-ceiling/certify.py 16 1800 .76317 .758
