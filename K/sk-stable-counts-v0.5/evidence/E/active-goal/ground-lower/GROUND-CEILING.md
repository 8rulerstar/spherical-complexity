# Independent zero-temperature Gaussian recursion

[구간산술 인증] The 22-step trial value is in \((0.76316695363262,0.76316701813342)\). Therefore the SK limiting maximum \(P<0.763167018134\). In particular, energies 0.76317 and 0.7632 exceed the limiting maximum. Any sufficiently narrow fixed open window around either energy is empty with high probability. The lower endpoint of the displayed trial enclosure applies to the trial value. A separate variational lower is needed for \(P\). [Exact trial](../ground-ceiling/trial-22.csv) · [Output](ground-fourier-22.log) · [Program](ground_midpoint.py)

[증명] The trial consists of consecutive intervals of lengths \(v_i\) with nondecreasing physical masses \(c_i\). Use terminal \(F(x)=|x|\) and recurse backwards by \(F\mapsto c^{-1}\log\int G_v(y-x)\exp(c F(y))dy\). Subtract \(\sum_i c_i(q_i^2-q_{i-1}^2)/4\). The covariance function per spin is \(q^2/2\). All row functions are even, convex and 1-Lipschitz by translation and Hölder's inequality. Adding a common diagonal Gaussian of variance \(1/2\) to the hollow Hamiltonian gives exact covariance \(nq^2/2\) and changes the normalized energy by \(o(1)\). An independent check on this covariance uses the second moment of the finite-temperature sum. Under uniform independent spins, \(R=n^{-1}\sum_i X_i\) for iid symmetric signs. When \(0<b<1\), \(E\exp(nb^2 R^2/2)\le(1-b^2)^{-1/2}\) by introducing a standard Gaussian and using \(\cosh x\le e^{x^2/2}\). This bounds \(EZ_n^2/(EZ_n)^2\) by a fixed constant. Paley-Zygmund and Gaussian concentration identify the pressure with its annealed value \(\log2+b^2/4\). Consistently, the high-temperature trial with constant physical mass \(b\) and terminal \(b^{-1}\log(2\cosh bx)\) gives pressure \(\log2+b^2/4\). [Auffinger and Chen, Theorem 1](https://arxiv.org/pdf/1606.05335#page=3) · [Talagrand, Theorem 1.1](https://annals.math.princeton.edu/wp-content/uploads/annals-v163-n1-p04.pdf#page=4)

## Certified spatial midpoint quadrature

[증명] For \(f(y)=G_v(y-x)e^{c F(y)}\), the distributional second derivative is a signed measure with \(f''\ge-f/v\) by convexity of \(F\) and the square of the logarithmic derivative. Its integral on the whole line is zero by Gaussian tails and the slope bound on \(F\), hence \(\int |f''|\le(2/v)\int f\). Integrating the degree-one Taylor remainder about each cell midpoint, or using a smooth convex approximation at a kink, gives per-cell quadrature error at most \(h^2/8\) times the variation of \(f''\) on that cell. Thus the infinite lattice midpoint sum differs from the integral by at most \(h^2/(4v)\) in relative value. Actual code divides the lower and upper sum by one plus and one minus this relative error, respectively.

[구간산술 인증] This midpoint calculation on the 11-step trial gives an upper 0.763183827878 at mesh \(1/1600\), and 0.763173080123 at \(1/3300\). Its lower endpoint excludes the deliberately incorrect trial ceiling 0.76314. [Coarse mesh](ground-midpoint-11.log) · [Fine mesh](ground-midpoint-11-fine.log)

## Fourier refinement

[증명] Suppose the next recursion, of mass \(C\) and variance \(w\), furnished \(F(x)=C^{-1}\log Z(x)\) where \(Z(x)=\int G_w(y-x)e^{C\Psi(y)}dy\). For its normalized tilted law and \(D=Y-x\), integration by parts gives \(E D^2=w+Cw E[D\Psi'(Y)]\le w+Cw\sqrt{E D^2}\), so \(\sqrt{E D^2}\le\sqrt w+Cw\). The identity holds for Lipschitz \(\Psi\) by approximation. At the complex argument \(x+iu\),
\[
 Z(x+iu)=Z(x)e^{u^2/(2w)}E\exp(iuD/w).
\]
When \(|u|\le d=\sqrt w/[2(1+C\sqrt w)]\), the real part of the expectation is at least \(1-u^2 E D^2/(2w^2)\ge7/8\). The logarithm on the right half plane extends \(Z^{c/C}\) holomorphically throughout this strip. Its modulus at height \(u\) is at most \(Z(x)^{c/C}\exp[(c/C)u^2/(2w)]\). The two strip boundary integrals of the absolute integrand \(G_v Z^{c/C}\) are therefore individually at most \(\exp[d^2/(2v)+(c/C)d^2/(2w)]\int f\). Shift the contour for each nonzero Fourier mode at \(2\pi k/h\), use Gaussian tails to let the vertical sides tend to infinity, and sum over the nonzero integers in the Poisson summation formula. The infinite lattice trapezoid relative error obeys
\[
 {2\exp[d^2/(2v)+(c/C)d^2/(2w)]\over \exp(2\pi d/h)-1}.
\]
At positive variance the real integrand and its derivatives decay with Gaussian tails, as required for Poisson summation. The terminal \(|x|\) step with variance \(v\) is integrated exactly. In units with \(x\ge0\), the returned function minus \(x\) is
\[
 cv/2+c^{-1}\log\{\Phi((x+cv)/\sqrt v)+e^{-2cx}\Phi((cv-x)/\sqrt v)\}.
\]

## Folded Gaussian sums and arithmetic

[증명] The code stores enclosures for \(F(x)-x\) at nonnegative mesh nodes. With \(x=i h\) the two half-lattice contributions after removing \(e^{cx+c^2v/2}\) use kernels \(G_v((j-i)h-cv)\) and \(e^{-2cx}G_v((j+i)h-cv)\). Both use the nonnegative weight \(e^{c(F(jh)-jh)}\), halved at zero. If the unknown input envelope is \(F(y)\le |y|+B\), the output envelope has \(B'\le B+cv/2+\sqrt v\). Indeed \(E e^{c\sqrt v |Z|}=2e^{c^2v/2}\Phi(c\sqrt v)\), and \(\log[2\Phi(s)]\le s\) for \(s\ge0\) since \(\Phi'(s)/\Phi(s)\le\sqrt{2/\pi}<1\). For radius \(k\) with \(kh>cv+10\sqrt v\), the Gaussian lattice tail beyond either retained interval is bounded by the corresponding univariate Gaussian integral starting at ten standard deviations, using each side's monotonicity. Across both folded kernels the cost is at most \(2 e^{cB}\operatorname{erfc}(10/\sqrt2)\). Domain widths shrink by the kernel radius, so no unaccounted outside nodes are required.

[구간산술 인증] The program integrates via real nonnegative direct binary64 convolutions, with complementary Gaussian tails, exponentials, logarithms and finite action in Arb. Individual node bounds are converted outwards with nextafter. For at most \(m\) nonnegative products the relative forward error of the dot product is bounded by \((2m+2)u/(1-(2m+2)u)\), \(u=2^{-53}\), under sequential or tree summation. The runtime bound is below \(10^{-9}\). The factors used to bound each result have sufficient slack to cover division by one minus this relative error. An absolute allowance of \(10^{-275}\) covers subnormal operations even under flush-to-zero for at most one million terms and inputs bounded by \(10^9\). Constant powers of two in the half weight at zero are exact for its normal input. The analytic-strip run evaluates the terminal Gaussian integral exactly with erfc. It requires the stated .76317 trial upper and rejects the deliberately false .76314 cutoff at the lower endpoint of the same computation. These comparisons test the integral itself.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B ground_midpoint.py 11 1600
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B ground_midpoint.py 11 3300
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B ground_midpoint.py 22 1300 --analytic
~~~

[수치만] For comparison, the extrapolation in the 42-step RSB computation gives 0.763166726566547. A finite numerical extrapolation supplies neither a certified lower bound nor this manuscript's upper. [Oppermann and Schmidt, page 4](https://arxiv.org/pdf/0801.1756#page=4)
