# SK endpoint verification

**[Interval certificate]** For the translated field family in the SK manuscript the middle-overlap pair comparison is strictly negative on all 109 slabs, covering $0.01\le |q|\le0.99$, for every $0.7578\le e'\le0.758$. The tested quantity is the ordered-pair excess for the specified gated subfamily. This audit concerns this tree and its scalar inputs. The separate analytic central and near-diagonal comparisons used to obtain the SK lower bound appear in K.

## Inputs and reproduction

Run the following from this directory with Python, mpmath and a C++20 compiler.

~~~sh
python3 -B replay_all.py
~~~

The run reads the decimal trial multipliers and slab selection from the bundled inputs directory. Its SHA-256 manifest matches the corresponding input files under `../../K/sk-stable-counts-v0.5/evidence/E/active-goal/e758-frame/shape-proof/`. The archived integral tables serve as comparison data. The final two tests receive their numerical inputs from **freshly integrated enclosures**. No verification code from K is imported. The reference leaf replay reads the split symbols in `reference-tree.gz`. Both recorded types of leaf are collapsed to one unlabelled leaf before testing.

The historical data record one node count per slab and omit split coordinates. For a comparison on its actual tree, a separate process inserted an observer into a SHA-256-pinned read-only copy in memory of the historical evaluator. A split is recorded as its coordinate; each first-level slab has its original decimal endpoints. The 109 counts match the original per-slab ledger. To regenerate this geometry, run `python3 -B replay_all.py --export-reference` in a Python environment also providing python-flint. Only that optional reference producer uses Arb. Binary child intervals split at the midpoint; the decoder checks at most 20 overlap splits per branch. The original decimal endpoints have at most four fractional digits, so all these dyadic midpoints are exact even in the original 28-digit Decimal context. In the verifier the endpoint coordinates are enclosed from the normalized dyadic fractions rather than reconstructed by repeated rounded operations. The two spin coordinates started at -1 and 1 and split at exact binary midpoints.

## Independent scalar inputs

[Proof and interval certificate] On the standardized field interval, the one-state density is proportional to the exponential of the sextic polynomial in the original decimal parameters. The program brackets its linear tilt by opposite signs of the unnormalized first moment. Its derivative is the second unnormalized moment, which is positive. Integrals on a panel of width $w$ use the $n$-point Gauss–Legendre rule. If the integrand has modulus at most $M$ within distance $R$ of every point of the real panel, the absolute quadrature error is bounded by


$$
 wM(w/R)^{2n}/[(2n+1){2n\choose n}^2].
$$


Indeed, interpolation with double nodes gives a remainder bounded by $\sup|f^{(2n)}|/(2n)!$ times the integral of the squared monic Legendre polynomial. Cauchy's derivative bound and that polynomial's explicit norm give the formula. The code uses $R=w$, encloses the shifted polynomial coefficients about the panel center and bounds each monomial in the complex disc of radius $3w/2$. The same estimate includes each additional power for the moments or the affine hinge weight. Node candidates are numerical. Disjoint rational brackets, sign reversals of the degree-$n$ Legendre polynomial, and the total root count prove all brackets. The weights are rigorously enclosed using $2/[(1-x^2)P'_n(x)^2]$. Root solving, the normalizer, moments through order eight, the single-state exponent, and 22 hinge integrals use interval mpmath.

[Proof and interval certificate] For each bank, sign and entropy plane the kernel is $\exp[P(x)+P(y)+dxy]$ on the fixed square. It factors a heuristic positive scale obtained from the trial itself. Subtracting its logarithm is exactly compensated in the output. On each rectangle the two tensor quadrature errors are bounded by the sum of the two one-dimensional errors times the other side length, using positivity and the total mass of the Gauss weights. Each complex disc has radius twice its panel width beyond the integration point, so the half-width factor for the enclosing center disc is five. Expanding about the rectangle center bounds the linear terms jointly with the interaction derivative, the polynomial remainder by shifted powers and the mixed interaction by $|d|\,|x-x_0|\,|y-y_0|$. The code refines whenever these error bounds are too large. Exponentially negligible cells contribute a rigorous interval from zero to their area times an upper bound. Upper entropy-plane normalizers are taken separately for each parity.

[Independent implementation] The 2D quadrature and box tests use an interval class with IEEE binary64 basic operations, gradual underflow, one representable step outwards, round-to-nearest, and FP contraction disabled. The logarithm uses a rational $1/128$ mesh, interval evaluation of its alternating series and an explicit remainder. The mesh values use correctly rounded Decimal logarithms with an absolute rounding allowance. The exponential uses interval range reduction on a $\log(2)/64$ mesh, an independently enclosed mpmath exponential table, and a degree-eight Taylor sum on residuals smaller than $0.012$. Its remainder is bounded by $2^{-74}$. Square roots use correctly rounded IEEE hardware square root and an outward step. Rounded model inputs and binary endpoints are enclosed on conversion. Solver guesses and quadrature stopping decisions supply no sign conclusions.

## Box inequality and controls

[Proof and interval certificate] At the top mean $m=1.516$, set $Q=1-q^2$, $t_s=1+sq$, $j_s=s\sqrt v x/t_s$, $k_s=x^2/t_s$, $z_s=1+sy-k_s$, and $f_s=smx+\sqrt v(1+sy)$. The field term is

$$
 B_0=-\tfrac12[(1+q)\log(1+q)+(1-q)\log(1-q)+\log Q]
 +(m\sqrt v qx+vq(y-q))/Q+v(1+q^2)x^2/(2Q^2).
$$

The program sums, for $s=\pm1$, the conditional channel

$$
 \lambda[k_s(m+j_s)+2j_sz_s]
 +\eta[f_s^2/t_s+j_s^2 z_s]
 -\tfrac12\log(1-2\eta z_s)
 +\frac{z_s^2(\lambda+2\eta j_s)^2}{1-4\eta z_s}.
$$

It adds $B_0-2\lambda a-2\eta(v+a^2+\tau)+a^2/2+\tau-1-\log\tau$ and an admissible entropy plane. The two macro axes $x,y$ are initially unrestricted in $[-1,1]$. Only the algebraic Gram inequalities, the two block means and the 22 checked hinge bounds remove cells as infeasible. Unlike the cleared-quadratic reference calculation, the new evaluator uses an explicit fixed Rayleigh multiplier chosen numerically at each box midpoint. Any real value gives a valid Chernoff upper. A fixed nonpositive norm multiplier provides concavity in $m$; hence the downward translation is bounded by the negative part of the derivative at $1.516$ times $0.0004$. Every interval test checks both denominator signs. The natural interval extension and a centered first-order bound with interval automatic derivatives are each upper bounds on the whole box. Untested boxes are subdivided. A second traversal starts directly from the 374,035 original leaves.

The same checker rejects the global cap $-0.0005$ and a separate alteration of the single-state credit from $a^2/2$ to $0.6a^2$ at $q=0.9425$. Original and modified tests use the same actual parameters. The rejected certificate alone does not prove that every alternate choice of multipliers fails. The exact slab-cover predicate rejects an actual missing interval. Shifting a legacy integral enclosure by $10^{-5}$ also makes the direct overlap comparison fail.

[Results](full.txt) · [Timings](timings.json) · [Per-slab independent counts](slabs.tsv) · [Original leaf results](reference-leaves.tsv) · [Enclosed scalar values](one-law.json) · [All 2D log integral bounds](normalizers.tsv)
