# The single-configuration exponent with a second-moment gate

[증명] Use the hollow SK matrix with independent entries above the diagonal of variance 1/n. Put m=2e, and let v₀>0. Count stable spin configurations with empirical field mean within η of m and empirical centered second moment n⁻¹Σ(hᵢ−m)² at most v₀+η. Take n to infinity before sending η down to zero. The same limit holds for the sample variance gate since the two statistics differ by at most η² inside the mean gate.

## Exact Gaussian density

[증명] Gauge conjugation makes the law of the aligned field vector independent of the spin. Its covariance is αI+11ᵀ/n with α=1−2/n. This statement includes the shared bond contribution 1/n to every pair of distinct rows. For n>2 the determinant is αⁿ⁻¹(1+α). Writing m̂ for the sample mean and v̂ for its centered second moment, the density is
$$
(2\pi)^{-n/2}[\alpha^{n-1}(1+\alpha)]^{-1/2}
 \exp\{-n\widehat v/(2\alpha)-n\widehat m^2/[2(1+\alpha)]\}.
$$
The determinant contributes zero in the log-per-spin limit. On moment gates with bounded mean and variance, replacing α by one in the log density changes it by O(1), uniformly in n large. Summation over spin configurations contributes exactly n log 2 to the logarithm of the expectation.

## Optimization and attainers

[증명] For a density μ supported on [0,∞) with mean m and variance v define its score by
$$
S(\mu)=\log 2-\tfrac12\log(2\pi)+H(\mu)-v/2-m^2/4.
$$
For a fixed such law with finite absolute log-density integral under μ, product sampling gives a lower exponent S(μ) in every fixed weak neighborhood intersected with open mean and second-moment gates containing its moments. Indeed the weak empirical distance, the mean, the second moment and n⁻¹Σlog μ(hᵢ) converge to their assigned values under μⁿ by the law of large numbers. Changing measure on this typical set in the exact density gives the claimed lower after shrinking the tolerances. The argument also works for a law at the limiting cap using v₀+η. A strict cap at fixed v₀ follows by approximation from v<v₀.

[증명] For a≥1 define ν(dx)=1{x≥0} exp(ℓx−ax²/2)dx/Z. For fixed a and m>0 there is exactly one ℓ giving mean m: the mean is strictly increasing with derivative Var(X)>0 and ranges from 0 to infinity as ℓ ranges over the real line. At fixed m,
$$
\frac{d\,\mathrm{Var}(X)}{da}
 =-\frac12\left(\mathrm{Var}(X^2)-\frac{\mathrm{Cov}(X,X^2)^2}{\mathrm{Var}(X)}\right)<0.
$$
The strict inequality holds since a quadratic is not affine on the support. As a tends to infinity, Var(X) tends to zero, e.g. by the explicit one-sided normal formula Var(X)≤1/a below. Let V₁ be the variance at a=1. If v₀≥V₁ take a=1. Otherwise there is a unique a>1 giving Var(X)=v₀. In both cases ν maximizes S over ALL densities with this mean and variance at most v₀. In fact
$$
S(\mu)-S(\nu)=-D_{\rm KL}(\mu\Vert\nu)+(a-1)(v_\mu-v_\nu)/2\le0.
$$
A singular law has infinite relative entropy against ν.

[증명] This entropy comparison also upper-bounds the actual finite-n count, without a compactness assumption on empirical measures. Divide the exact Gaussian density by the density of νⁿ. Its log per coordinate is a sum of a constant, −ℓm̂, (a−1)v̂/2, and (a/2−1/4)m̂², up to O(1/n) uniformly on the gate. Using a−1≥0 and the mean tolerance bounds this by its limiting ν-typical value plus O(η+1/n). The factor multiplying a slack variance at a=1 is zero. Integrate under νⁿ, then combine with the product-sampling lower. This proves the annealed exponent. Narrow neighborhoods of any prescribed μ with matching moment gates also have the entropy upper obtained by coarse-graining under a Gaussian reference and refining the finite partitions (the finite-partition characterization of relative entropy); this refinement is unnecessary for the optimal gate result.

## Scalar formulas and verification

[증명] Put s=φ(t)/Φ(t), u=t+s, a=(u/m)² and ℓ=t√a. The normal conditioned to be positive has mean u/√a and variance (1−su)/a. In the active case determine t from 1−su=v₀(u/m)². Equivalently ν is the law of (Z+t)/√a given Z≥−t for a standard normal Z. Taking its log density gives H(ν)=½log(2π/a)+log Φ(t)+(1−ts)/2. Thus at v₀=2−2e the optimized exponent is
$$
S_*(e)=\log(2\Phi(t))-\tfrac12\log a+(1-ts-v_0)/2-e^2.
$$
On the upper branch D(e,0)>0 the variance constraint binds. At the critical energy a=1. In the active region the envelope derivative is
$$
S_*'(e)=2(a m-\ell)-2e-(a-1)=\{1-2e^2+e-a(2-e)\}/e <0.
$$
for 0<e<1, using a≥1 and a m−ℓ=√a s=(1−a v₀)/m. This gives uniqueness of the bracketed zero. Enlarging the trial density family cannot raise this annealed optimum under the same gate.

[구간산술 인증] field_rates.py uses directed Gaussian CDF and density bounds, with sign checks on both ends of every root enclosure. The script compares a valid exponent floor to a shifted floor using the same computation. Results appear in field-rates.csv and certificate.log.

[수치만] quadrature.py solves instead for (ℓ,log a) using direct quadrature of the half-line moments of orders 0, 1 and 2. Compare quadrature.log. These four sample values are annealed exponents. A typical lower at an individual energy additionally needs a disorder argument.
