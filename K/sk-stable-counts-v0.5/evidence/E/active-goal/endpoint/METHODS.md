# An energy-shell upper bound for one-flip stable counts near the SK optimum

[증명] For the zero-field hollow SK matrix write \(H(x)=\sum_{i<j}g_{ij}x_ix_j/\sqrt n\). Let \(Y(e,r)\) count one-flip stable spins with \(|H/n-e|<r\). Every such configuration contributes at least \(\exp[n\beta(e-r)]\) to the finite-temperature partition function \(Z_\beta=\sum_x e^{\beta H(x)}\). Thus the local sequential upper exponent is at most \([p_{\rm SK}(\beta)-\beta e]_+\), in probability and for \(n^{-1}\mathbb E\log(1+Y)\). Here \(n\to\infty\) precedes \(r\downarrow0\). Gaussian Poincaré gives concentration of \(n^{-1}\log Z_\beta\) at any fixed \(\beta\), as its squared Lipschitz constant is at most \(\beta^2/(2n)\). The local log count is bounded by \(\log2+O(1/n)\). [Talagrand, Theorem 1.1 and equation (2.15)](https://annals.math.princeton.edu/wp-content/uploads/annals-v163-n1-p04.pdf#page=8)

[증명] A separate conditioning argument using the Gibbs law on a random subset gives the stronger bound \([p_{\rm SK}(\beta)-\beta e-\kappa(\beta)]_+\) for \(e>.65\), with explicit \(\kappa>0\) for each finite \(\beta\). This implies a strict gap from the typical count of *all* configurations in the same energy shell for \(.65<e<P\). The tabulated improvements below already follow without this small correction. No lower estimate on the stable count comes from the shell upper. [Conditional Gibbs proof](BLOCK.md)

## Fixed admissible Parisi trial

[증명] Use \(a=.367,\ b=1.17,\ c=3.549,\ s=.558,\ t=.909\). For \(\beta\ge c\) the three masses \(a/\beta,b/\beta,c/\beta\) on the successive intervals \([0,s),[s,t),[t,1)\) define an admissible Parisi cumulative distribution, with the remaining atom at 1. The zero mass required at the origin in the discrete recursion and the final unit mass can both be placed on zero-length intervals. Define \(T_{m,v}f(x)=m^{-1}\log\mathbb E\exp[m f(x+\sqrt v Z)]\), \(f_\beta(x)=\beta^{-1}\log(2\cosh(\beta x))\). A trial pressure for \(p_{\rm SK}(\beta)\) is
\[
 U_\beta=\beta\big\{(T_{a,s}T_{b,t-s}T_{c,1-t}f_\beta)(0)
 -[a s^2+b(t^2-s^2)+c(1-t^2)]/4\big\}.
\]
Talagrand's covariance is \(\xi_\beta(q)=\beta^2q^2/2\) here, up to an \(O(1/n)\) covariance per spin, and \(h=0\). The terminal \(\log2\) is included exactly once. Trial masses and the limiting pressure are dimensionless. The same plateaus were used for the zero-temperature endpoint in Task C. [Finite-temperature recursion, equations (1.6) to (1.13)](https://annals.math.princeton.edu/wp-content/uploads/annals-v163-n1-p04.pdf#page=2) · [C trial](../../../C/ground_trial.md)

## Directed quadrature

[증명] Let \(d=1-t,\ Y\sim N(x,d),\ h=c/\beta\in(0,1)\). The innermost moment is \(\mathbb E[e^{c|Y|}(1+e^{-2\beta|Y|})^h]\). For \(0\le u\le1\), its generalized-binomial polynomials through degree 6 and 5 respectively bound \((1+u)^h\) below and above by Taylor's formula and the sign of the next derivative. Every term uses the exact folded-normal moment at \(k=c-2j\beta\),
\[
 \mathbb E e^{k|Y|}=e^{k^2d/2}
 \{e^{kx}\Phi(x/\sqrt d+k\sqrt d)+e^{-kx}\Phi(-x/\sqrt d+k\sqrt d)\}.
\]
The implementation uses erfc on the small tail directly. Convexity of \(f_\beta\) and Hölder's inequality imply convexity after each log-moment transform. Hence all positive exponentials of transformed functions are convex. For \(x=x_i+u h_0\) in a uniform mesh cell use the upper chord \((1-u)f_i+u f_{i+1}\), and the lower extrapolation \((1+u)f_i-u f_{i-1}\). They bound the actual integrands, even if an interval endpoint approximation has different curvature. The algorithm integrates these linear functions against the exact Gaussian cell mass and integral of the linear coordinate. It rounds designated positive coefficients and function values outward to scaled integers. The lower estimate discards the tail and may be increased to zero if the truncated lower estimate is negative.

[증명] For the middle convolution, with \(v=t-s\) and \(R=5\), its input is bounded by \(2^{b/\beta}2^{b/c}\exp(bcd/2+b|x|)\). Its right and left Gaussian tails together are at most \(K e^{b|x|}\Phi((bv-R)/\sqrt v)\), where \(K=2^{1+b/\beta+b/c}\exp(bcd/2+b^2v/2)\). The unrestricted middle convolution is also bounded by \(K e^{b|x|}\). Consequently the outer tail beyond \(R_0=6\) is bounded by \(2K^{a/b}\exp(a^2s/2)\Phi((as-R_0)/\sqrt{s})\). The mesh width is \(1/256\). Arb uses 160 bits before directional rounding to integer multiples of \(10^{-35}\).

[구간산술 인증] The 15 specified values of \(\beta\) give 15 upper affine functions \(U_\beta-\beta e\) applicable at **every** energy. This computes pointwise upper bounds without minimization over all Parisi measures. At fixed \(.760\) the earlier certified C trial exceeds .0353910 and this calculation gives an upper below .029883. At .76317 the earlier value exceeds .0314428 and this calculation gives an upper below .006814. The \(\beta=16\) trial there has value above .00630, so the deliberately stronger upper bound .00630 for that trial fails on actual computation. Its lower endpoint is a bound on this trial value only. A separate direct floating-point Gaussian convolution uses \(\log(2\cosh)\) at grid spacing .0025 and no folded-normal moments or polynomial approximations. All 15 values fall within the directed intervals. [Directed values](bounds.csv) · [Independent computation](direct.csv) · [Previous certified values](../../margin/certified.csv)

[구간산술 인증] A tighter bound on the numerical ground-state depth is not assumed. In particular, .76317 is a specified decimal depth and can be used on either side of the unknown exact \(P\). The previous independent-disorder packing bound proves that the local normalized log count is zero at \(P\) itself. It can be combined pointwise with the affine upper bounds in this note. [Earlier packing proof](../../../C/packing.md)

## Source checks

[증명] Panchenko gives differentiability of the Parisi free energy with respect to the active pure \(p=2\) parameter in Theorem 1. This identifies the unconstrained energy-shell entropy at each interior depth using ordinary exponential tilting. It does not give a count under the local-field inequalities. McKenna and Wu's Theorem 6.1 concerns annealed energy-constrained gapped-state counts. Aronow and Lopatto examine finite-size errors and fluctuations of the unconstrained quenched pressure and ground state. [Panchenko, Theorem 1](https://arxiv.org/pdf/0709.1514#page=2) · [McKenna and Wu, Theorem 6.1](https://arxiv.org/html/2611.08374) · [Aronow and Lopatto](https://arxiv.org/abs/2609.09103)

[수치만] On December 8, 2026 KST the GitHub code query “quenched complexity” plus “one-spin-flip” and repository query “Sherrington Kirkpatrick quenches metastable” returned empty lists via the connector. The Semantic Scholar citations API returned zero indexed citations for arXiv:2611.08374. OpenAlex returned 12 works for “Sherrington Kirkpatrick quenched complexity” from November 1 onward, including McKenna and Wu. Screening the returned titles did not identify a direct computation of the target quenched exponent. Prior searches and dynamical SK computations are linked below. These queries have limited coverage. [OpenAlex query](https://api.openalex.org/works?search=Sherrington%20Kirkpatrick%20quenched%20complexity&filter=from_publication_date%3A2026-11-01&per_page=15) · [Semantic Scholar query](https://api.semanticscholar.org/graph/v1/paper/ARXIV%3A2611.08374/citations) · [Dynamical comparison](https://arxiv.org/abs/2405.04267) · [E source record](../../sources/E.md)

## Reproduction

[구간산술 인증] Run with assertions enabled, Python, NumPy, SciPy and python-flint. The third command recomputes the critical trial, the false threshold and the displayed improvements against the previous certified bounds.

~~~sh
python -B shell_trial.py > pressure.log
python -B direct.py > direct.log
python -B controls.py > controls.log
~~~

## Files and log

[증명] The files in this directory are grouped by purpose.

- [BLOCK.md](BLOCK.md) proves the conditional Gibbs inequality and its relation to the unconstrained energy-shell entropy.
- [METHODS.md](METHODS.md) derives the finite-temperature upper bound and records numerical and external checks.
- [shell_trial.py](shell_trial.py) computes the finite-step trial with directed rounding. [pressure.csv](pressure.csv) contains both ends of each pressure interval, [bounds.csv](bounds.csv) lists the chosen temperature at each energy, and [pressure.log](pressure.log) records the run.
- [direct.py](direct.py) evaluates the original terminal condition by Gaussian convolution. [direct.csv](direct.csv) and [direct.log](direct.log) record all 15 comparisons.
- [controls.py](controls.py) repeats the critical endpoint calculations and tests altered thresholds. [controls.log](controls.log) contains the results.

[구간산술 인증] December 8, 2026 KST. 00:50 checked the standard energy-shell bound and the earlier zero-temperature and packing estimates. 00:52 enclosed 15 finite-temperature trials and checked all of them by direct convolution. The coarse uniform approximation to the thermal terminal condition lost too much at moderate energies. 00:57 derived the conditional block argument, using a typical fraction of good blocks at fixed disorder. 00:58 recalculated the two principal improvements and the false-threshold controls. At .750 and .755 the tested thermal trials give a weaker upper than the spectral estimate. No matching lower was obtained at the tabulated deep points. A next step is to compare the shell pressures with a variational problem retaining the local stability event.
