# Entropy of weak-field flips and their reverse decoding

[증명] [구간산술 인증] In the zero-margin hollow Gaussian SK model, the typical local upper exponents of the stable count obey the three bounds below.

|Depth|Certified Gibbs-shell upper used|Proved debit from stability|Stable upper|
|---:|---:|---:|---:|
|0.760|0.025519025200|>0.00003082132|0.025488203879|
|0.762|0.013528663694|>0.00000983824|0.013518825446|
|0.763|0.003565734970|>0.00000072669|0.003565008272|

 The finite-temperature trial evaluation also gains precision. The results apply to the local limsup in probability and to the successive limsup of the mean of \(n^{-1}\log(1+Y)\). The input shell has fixed width during the size limit, which is followed by a vanishing-width limit. [Directed point estimates](bounds.log) · [Trial parameters](bounds.csv)

## Conditional entropy of the unrestricted neighbors

[증명] Let \(A\) have zero diagonal and independent symmetric Gaussian bonds of variance \(1/n\), \(H(x)=x^\top Ax/2\), and \(h_i(x)=x_i(Ax)_i\). Fix a matrix and put the uniform law on its counted stable spins with at least \(k=\lfloor\theta n\rfloor\) fields in \([a,b]\), where \(0<a<b\). For each such \(X\) choose a deterministic subset \(W(X)\) of exactly \(k\) qualifying indices. Independently flip each chosen index with probability \(p\), obtaining the indicator vector \(S\) and the unrestricted spin \(Y\). Writing \(X_W\) for the signed vector supported on \(W\), hollowness gives the exact conditional mean energy
\[
 E[H(Y)\mid X]=H(X)-2p\sum_{i\in W} h_i(X)+2p^2 X_W^\top A X_W.
\]
If \(\|A\|\le K=2.001\), the mean normalized energy drop lies between \(2\theta p(a-Kp)+o(1)\) and \(2\theta p(b+Kp)+o(1)\). Moreover \(\operatorname{Var}(H(Y)\mid X)\le2K^2 n\) by independent-coordinate replacement: each replacement changes the energy by at most \(2|(AY)_i|\), and \(\sum_i(AY)_i^2\le K^2n\). Thus for each fixed positive energy slack, every seed has at least \(\exp[n\theta H_2(p)-o(n)]\) distinct unrestricted neighbors in that nearby energy range. This follows by Chebyshev and binomial typicality, since each typical output from that seed has probability at most \(\exp[-n\theta H_2(p)+o(n)]\). There is no assumption that the resulting neighbor is stable.

[증명] To count the seeds, decode the flip at each site by \(\widehat S_i=1_{\{h_i(Y)<-a/2\}}\). False positives and false negatives both require the one-sided event
\[
 X_i\sum_{j\in W} A_{ij}X_j S_j\ge a/4 .
\]
Indeed an unflipped site's initial aligned field is nonnegative, and a flipped site's initial field is at least \(a\). The sign on the exterior does not need to be inferred. If the mean fraction of decoder errors is at most \(\delta<1/2\), then \(H(S\mid Y)\le nH_2(\delta)\) by the bitwise error indicators and entropy subadditivity. The maps \((X,S)\leftrightarrow(Y,S)\) are inverse bijections. Consequently
\[
 \log N+k H_2(p)=H(Y)+H(S\mid Y)
 \le \log Z_{\beta}-\beta E H(Y)+n H_2(\delta),
\]
where \(N\) is the number of qualifying seeds at the target energy. Empty classes require no estimate. This accounts for all preimages in the entropy inequality without requiring a worst-case preimage bound for every neighbor. On taking the two limits the resulting upper is the Gibbs shell upper minus
\[
 G=\theta[H_2(p)-2\beta p(b+Kp)]-H_2(\delta).
\]

## A uniform bound on decoding errors

[증명] Put \(d=.0001\), \(r=.01\), and choose a positive real threshold \(z\). Define
\[
 K_\theta=\theta z^2+2z\varphi(z)+2(1-z^2)\Phi(-z)+.0001,\quad
 s=2\sqrt{H_2(d)+d\log(1+2/r)}+.0001,\quad
 B=(\sqrt{K_\theta}+s)^2/(1-r)^2 .
\]
With high probability, uniformly in sets \(|W|\le k\), every row has \(V_i=\sum_{j\in W}A_{ij}^2\le K_\theta\). Indeed bound the sum of the largest squares of \(n\) independent standardized Gaussian entries by \(k z^2+\sum_j(g_{ij}^2-z^2)_+\), divide by \(n\), and use exponential concentration of this iid sum. The extra .0001 allows a union bound over the rows. The deterministic missing diagonal reduces this sum. The same argument or a chi-square estimate gives \(n^{-1}\sum_i V_i\le 1.0001\theta+o(1)\) simultaneously for all such sets by bounding all full column squared norms. Also \(\max_{ij}|A_{ij}|=o(1)\) and \(\|A\|\le2.001\) with high probability. [Anderson, Guionnet and Zeitouni, Theorems 2.1.1 and 2.1.22](https://www.wisdom.weizmann.ac.il/~zeitouni/cupbook.pdf)

[증명] With high probability \(\|A_{D,W}\|^2\le B\) for all \(|D|\le\lfloor dn\rfloor,\ |W|\le k\). For a fixed unit vector \(t\), in full GOE the law of \(At\) equals that of \((g+g_0t)/\sqrt n\) for independent standard Gaussian vector \(g\) and scalar \(g_0\), by direct covariance. Thus the expectation of \(\max_W\|(At)_W\|\) is at most the square root of the preceding raw row-mass estimate without its .0001 slack, plus \(O(n^{-1/2})\). This maximum is \(\sqrt{2/n}\)-Lipschitz in the standardized GOE entries. Its concentration bound at positive deviation \(s\) is \(\exp[-ns^2/4]\). Take an \(r\)-net on the unit sphere of each support of size \(\lfloor dn\rfloor\), extend smaller supports by zeros, and sum the tail over at most \(\binom n{\lfloor dn\rfloor}(1+2/r)^{\lfloor dn\rfloor}\) net vectors. Approximating any maximizing vector by a net point costs the multiplicative factor \((1-r)^{-1}\) for the supremum norm. Removing the full-GOE diagonal adds \(o(1)\) in operator norm, absorbed by the fixed positive slacks. Transposition gives the asserted order of the two index sets. [Gaussian concentration, Boucheron, Lugosi and Massart, Theorem 5.6](https://academic.oup.com/book/26549)

[증명] Conditional on a seed, define \(g_i=X_i(AX_W)_i\). The mean of the potential decoder obstruction is \(pg_i\). For \(0<\eta<1\), the number with \(pg_i>\eta a/4\) is at most \(n\delta_1+o(n)\), where
\[
 \delta_1={16B\theta p^2\over (\eta a)^2}<d .
\]
To prove this, take any subset of the exceeding indices of size at most \(\lfloor dn\rfloor\); its sum of squared means is at most \(Bkp^2\). Since the resulting upper is strictly less than \(dn\), the bound applies to the whole exceeding set. For all other indices, centered Bernoulli noise must exceed \(c=(1-\eta)a/4\) to produce an error. Its variance is \(p(1-p)V_i\). Uniformly over all arrays of signs and all retained subsets the tail probability is at most \(\Phi[-c/\sqrt{p(1-p)V_i}]+o(1)\), interpreting the expression as zero if \(V_i=0\). To prove uniformity take any subsequence of arrays, extract a limit for the bounded \(V_i\), and use the independent triangular-array central limit theorem when that limit is positive. The largest coefficient tends to zero uniformly, proving the Lindeberg condition for fixed \(p\). If the limiting variance is zero, Chebyshev suffices.

The function \(v\mapsto\Phi[-c/\sqrt{p(1-p)v}]\) is convex on \([0,K_\theta]\) whenever \(c^2/[p(1-p)K_\theta]\ge3\), as follows by differentiating twice. It is therefore below the chord joining its endpoints. Averaging the individual errors gives the admissible asymptotic bound
\[
 \delta=\delta_1+{1.0001\theta\over K_\theta}
    \Phi\!\left(-{c\over\sqrt{p(1-p)K_\theta}}\right).
\]
All concentration events above concern the bond matrix alone. The set of eligible weak fields can depend arbitrarily on both the seed and the bonds. No independence between the actual environments of two neighboring spin configurations is assumed.

## Seeds deficient in moderately weak fields

[증명] Use the single-state Gaussian row bound and spectral angular test for the complementary class, with target mean \(m=2e\), \(d_0=2-m\) and limiting row variance \(v\). A quadratic supporting trial with \(0<u<1\) and real linear coefficient \(l\) gives the capped cost \(f(u)=[\log(1+u)-u+u^2/2]/2\). Put \(g=-u^2/[2(1+u)d_0]\), \(a_0=1-2g\). The comparison law is \(N(l/a_0,1/a_0)\) restricted to \([0,\infty)\). Let \(\pi\) be its mass on \([a,b]\). Under this product law the event of fewer than \(\theta n\) such fields pays at least \(D(\theta\Vert\pi)\) per site whenever \(\theta<\pi\), by the binomial Chernoff inequality. This estimate may be applied after the same supporting field tilt, independently of the actual field variance. Conditional on the row the angular bound remains unchanged. Hence on \(v\le2d_0\) subtract this additional debit from the scalar supporting upper. On \(v\ge2d_0\) the original upper \(\Sigma(e)-f(1)\) already excludes the displayed values. During diagonal coupling the field interval in the GOE comparison can be contracted to \([a+2\epsilon,b-2\epsilon]\); the tilted normal assigns no boundary mass, so the limiting debit is unchanged. The annealed product bound without the angular event gives a separate upper using an arbitrary linear tilt and its own binomial cost. [Spectral proof, sections on the field distribution and scalar certificate](../spectral/PROOF.md)

[증명] The logarithm of the sum of the rich-class and deficient-class counts has limiting upper bounded by the larger of the two class exponents (and zero for \(\log(1+Y)\)). The typical pressure upper uses finite temperature and is independent of the row tilt used in the deficient class. Boundedness of \(n^{-1}\log(1+Y)\) transfers the high-probability local upper to its mean.

## Numerical checking and scope

[구간산술 인증] The Arb verifier evaluates both class bounds, the Gaussian error probabilities and the sparse-operator-net constants. The faulty tighter cutoff is tested on the same estimator with a lower enclosure above that cutoff. Its failure concerns this upper construction. The finite-temperature upper is recomputed at two spacings by the Fourier Gaussian recursion with an exact top plateau. In the last integral below the plateau, the finite-temperature terminal \(f_\beta\) is itself \(T_{\beta,1} f_\beta-\beta/2\); the complex-strip lemma therefore applies unchanged. [Entropy verifier](certify.py) · [Trial integration](thermal_refine.py) · [Fourier and arithmetic proof](../ground-lower/GROUND-CEILING.md)

[수치만] A floating-point parameter search chooses the field interval and the flip probability. The proof uses the fixed decimals in the CSV. At 0.757 the existing angular upper is below the thermal trial upper by several thousandths. The present argument only subtracts the decoder credit from the unrestricted Gibbs pressure. It gives no justification for subtracting the credit from the angular stable-count upper. In particular the neighbors may have negative fields, an event excluded by that angular bound. [Existing table](../comparison/table.csv) · [Search](optimize.py)


The 0.763 trial uses a finite-temperature truncation and rescaling of the 16-step zero-temperature proposal and a final unit-mass plateau. Its finite-temperature parameters are fixed in the CSV. Both Gaussian integrations bound the indicated trial before the separate stability argument. [Finite-temperature parameters](high-thermal-trial.csv) · [Directed integration](deep-thermal.log) · [Independent real quadratures](replay.log)

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B thermal_refine.py
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B deep_thermal.py
python3 -B certify.py
python3 -B replay.py
~~~
