# Counting in a shared spectral sector

[증명] Fix a typical deterministic sequence of real GOE spectra with semicircle limit \(\sigma\) and edges tending to \(\pm2\). Suppose the spin's limiting directional spectral measure is \(\nu=p\delta_2+(1-p)\mu_0\), with \(0<p<2/\pi\) and \(\mu_0(\{2\})=0\). Let \(a=\sqrt p\), \(m_0=\int x\,d\mu_0\), \(v_0=\int (x-m_0)^2d\mu_0>0\), \(K=(2-m_0)a\), \(B^2=(1-p)v_0\). Write \(I_0=D(\sigma\Vert\mu_0)/2\). Size tends to infinity before the profile and energy windows shrink. All assertions for a logarithmic count refer to its positive rate; the bound for \(\log(1+Z)\) is truncated at zero. For any fixed real \(l,\eta,\zeta\) and \(c>0\), define
\[
 w(y)=\frac{\exp\{ly+(\eta+\zeta y)^2/(2c)\}}{\sqrt c}
 \Phi\!\left(\frac{(m_0+Ky)\sqrt c}{B}+\frac{\eta+\zeta y}{\sqrt c}\right),\quad
 A=-I_0-la+(c-1)/2+E\log(w(Z)+w(-Z)),\quad Z\sim N(0,1).
\]
Then \(A\) bounds the local typical rate at this profile, even when the mass approaching the edge is spread over a growing number of eigenvectors. In addition, define the signed-site response and its component perpendicular to the anchor by
\[
 m_t(z)=\frac{w(z)-w(-z)}{w(z)+w(-z)},\quad c_t=E[Z m_t(Z)],\quad f(z)=m_t(z)-c_t z,\quad V_t=E f(Z)^2.
\]
If a common oriented sector carries rate \(J>0\), the expected overlap \(\bar q\) of two independent uniform members satisfies in the limiting sector convention
\[
 \bar q\ \ge\ p+\left(\sqrt{V_t}-\sqrt{2(A-J)}\right)_+^2.
 \tag{1}
\]
Equivalently a sector constrained by \(\bar q\le q\) must pay a further loss of at least \((\sqrt{V_t}-\sqrt{q-p})_+^2/2\) relative to this trial. A positive exponent for the entire restricted profile can be realized to arbitrarily small exponential accuracy inside a sector because the sector partition has arbitrarily small exponential cost. This observation does not impose the overlap constraint on replicas drawn from different sectors. The older [single marked eigenvector expression](../edge-coordinate/ANCHORED.md) and [subspace partition](../band-sectors/PROOF.md) provide the two ingredients for this calculation.

## Reduction to a marked direction

[증명] Use a top band \([2-b,\infty)\) with an atomless lower cutoff for \(\nu\), and replace the eigenvalues in the band by 2, retaining their eigenspaces. The operator error is at most \(b+o(1)\). A spin of unit normalization changes energy per site by at most half this error. The vector of aligned fields in physical units has root-mean-square displacement at most this error. Hence the hard positivity indicator for the original fields is bounded above by the product of the relaxed weights \(\exp[-L(h_i)_-]\) for the flattened fields, times \(\exp[n L(b+o(1))]\), for any fixed \(L>0\). Fixed polynomial tests of spectral measures are continuous under this operator change on the bounded bulk. This argument also absorbs an independently added Gaussian diagonal of small norm when returning the upper to hollow SK, with the usual slightly expanded windows. [Diagonal comparison](../spectral/PROOF.md)

[증명] Take a deterministic Euclidean \(r\)-net on the sphere of *spectral coefficient vectors* in the band, independent of the Haar basis. Assign each passing spin to the sector of a nearest direction to its normalized band projection; discard empty sectors. The number of directions is at most \((1+2/r)^{k_n}\), with \(k_n/n\to\sigma([2-b,2])\). For each fixed net point, its physical image \(z\) is Haar on the sphere and is an eigenvector of the flattened matrix. Conditional on \(z\), the complementary matrix has a Haar eigenbasis with fixed complementary spectrum (including the band multiplicity minus one at 2). This follows by right-multiplying the original eigenbasis by a deterministic rotation inside the flattened band that sends a coordinate column to the net point. Thus its angular law is exactly that of a matrix with a marked eigenvector. This conditional statement is needed only for a deterministic net index. The union estimate over net indices is taken afterwards.

[증명] A spin \(u\) in this sector has \(u^t z=a'+o(1)\), where \((1-r^2/2)\sqrt{\nu(B_b)}\le a'\le\sqrt{\nu(B_b)}\) up to the gate tolerance. On the complement the measure for \((u-a'z)/\sqrt{1-a'^2}\) is obtained by removing \(a'^2\delta_2\) from the flattened spin measure and dividing by \(1-a'^2\). As \(b,r\) and the tolerance go to zero, the complementary measures converge weakly to \(\mu_0\). At finite \(b\) the reference spectral law likewise contains a band atom. The upper on the complementary Dirichlet probability follows using any fixed finite weak tests for the reverse entropy. Explicitly, at a bin partition with continuous endpoints the cost is \(\frac12\sum\sigma_b(I)\log(\sigma_b(I)/\mu'(I))\), where \(\sigma_b\) is the finite-band reference and \(\mu'\) is a candidate complement. Each fixed set of bins chosen before \(b\) shrinks gives the desired lower limit of the cost. Refining after this step gives \(I_0\) even for profiles with other atoms, by the entropy partition formula. [Real Haar bin-Gram calculation](../../../F/HAAR-SOURCE.md)

[증명] Given the projection overlap and the complementary spectral weights, the remaining field is uniform spherical on the complement of the marked direction and the projected spin. In spin gauge the fields are \(m'_0+(2-m'_0)a' y_i+B' r_i\), where \(y_i=x_i\sqrt n z_i\), \(B'^2=(1-a'^2)v'_0\). The residual \(r\) is uniform with mean zero, orthogonal to \(y\), with squared norm \(n\). The normalized projection of independent real Gaussian entries gives this law. Impose typical shells for their two removed coordinates and norm, independent of the normalized remaining direction. Errors in the empirical orthogonality constraints, norm, and soft penalty vanish as shell width shrinks at fixed \(L\). Inserting the tilts \(l,\eta,\zeta,c\), dropping the shells, and summing the two signs at each site gives the displayed \(A\), initially with a soft half-line integral. A spin weight \(\exp[\lambda\sum_i x_i f(\sqrt n z_i)]\) multiplies the two local integrals by \(e^{\pm\lambda f}\). The parameter \(\lambda\) here is any fixed real number. For uniformity at fixed \(L\), the dependence on \(a',m'_0,B'\) can be bounded by a finite cover, using the Lipschitz penalty and Gaussian norm shells before dropping them. The logarithms of all resulting integrals summed over signs are continuous and bounded in absolute value by \(C(1+z^2)\). The upper follows by completing the square; a lower uniform in \(L\) follows by integrating the appropriate Gaussian over a unit interval strictly within the stable half-line. This lower works for the hard limit as well.

[증명] Simultaneously for all net directions the empirical averages of the needed finitely many site functions approach their Gaussian expectations in the successive limits. For a bounded Lipschitz test, the iid Gaussian representation of a spherical vector and its typical norm shell yield an exponential tail at fixed tolerance. A continuous test with growth at most quadratic is approximated on a compact by such a test. To control the tail uniformly, approximate a bounded truncated square, use \(n^{-1}\sum_i(\sqrt n z_i)^2=1\), and then increase the cutoff. Choose \(b\) small enough for the net exponent to be below all the finitely many concentration rates. For the complementary basis expectation apply Markov on this good event, summing over the net (no independence among indices is required). Equivalently each sector weighted partition sum has upper rate the computed one-direction bound plus \((k_n/n)\log(1+2/r)\) and arbitrary slack, simultaneously. Choose the calculation parameters and slack, then \(L\) large, \(r\) small, \(b\) small, and then the spectral tolerances. For example, for fixed \(r,L\) take \(b\) sufficiently small to absorb the net exponent and \(Lb\); use the profile neighborhood only after fixing the band. Returning through these limits gives the hard integral by dominated convergence. These estimates prove the upper over entire atoms, retaining the choice of their sector direction.

[증명] For a uniform spin in any qualifying sector let \(m_i=E x_i\), \(y_i^0=\sqrt n z_i\), \(h=n^{-1}\sum_i m_i f(y_i^0)\). Jensen's inequality inside the sector and the preceding weighted Markov bound give, for any fixed \(\lambda\),
\[
 J+\lambda h\le A+E\log\frac{w(Z)e^{\lambda f(Z)}+w(-Z)e^{-\lambda f(Z)}}{w(Z)+w(-Z)}
 \le A+\lambda V_t+\lambda^2 V_t/2.
\]
The second inequality is the scalar Hoeffding lemma on a random sign with mean \(m_t(Z)\), conditionally at fixed \(Z\); \(E m_t f=V_t\). A countable dense choice of \(\lambda\) suffices, or finitely many approximants for a desired error. Thus \(|h-V_t|\le\sqrt{2V_t(A-J)}\). Since \(E Z f(Z)=0\) and \(\sum m_i y_i^0/n\to a\), projection onto the two asymptotically orthogonal empirical columns yields \(\bar q=\sum m_i^2/n\ge p+h^2/V_t\) if \(V_t>0\). This proves (1); for \(V_t=0\) direct Cauchy-Schwarz suffices. Within such a sector a mean-overlap lower implies a positive fraction of ordered pairs exceed any strictly smaller threshold.

## Two fixed depths

[구간산술 인증] At the scalar-optimal directional profile the following values use fixed decimal dual coefficients, so optimality of any numerical dual search is unnecessary. Rows give the old geometric bound \(Q\), a forced overlap for sector rate \(J\ge A-10^{-5}\), and the per-spin extra loss from the same trial if the sector mean were exactly \(Q\). Directed values below are displayed as nearest approximations. [Directed enclosures and coefficients](certify.py) · [Output](certify.log) · [Independent Gaussian integral and spectral cost](replay.log)

| depth | \(U\) | sector upper \(A\) | \(Q\) | forced overlap | extra loss at \(Q\) |
|---:|---:|---:|---:|---:|---:|
| .72 | .079429981536355 | .079160304984526 | .270700025938540 | .274421057820441 | .000381577206742 |
| .75 | .042002494586930 | .039684360586292 | .414797935477007 | .421691146936126 | .000321912860309 |

[구간산술 인증] On \([0,10]\) the implementation uses analytic Arb quadrature. For positive \(z\) the positive branch gives \(\log(w(z)+w(-z))\ge-\log2\); the input inequalities give an absolute bound \(3(1+z^2)\). The tails of the site mean and its square are controlled by one. The shifted claim \(U-A>.0002698\) at .72 is rejected by the very same trial interval, which verifies \(U-A>.0002696\). [수치만] The independent calculation uses direct half-line integration of the residual field, a complementary semicircle log integral, different scalar saddle equations and two quadrature orders. The upper \(A\) is a restricted-profile typical bound. A supremum over competing profiles still has to pay for moving their mass between the upper band and the bulk before one can infer this size of decrement for the unrestricted SK count.

[증명] For scalar-optimal profiles approaching the critical depth, a stronger conditional scaling follows from the signed third Hermite moment, independently of fitting the four tilt parameters. If their rate reaches \(U-o(p^3)\), sectors carrying the exponential count must support overlaps at least \(p+(.48458840870649-o(1))p^3\). [Critical argument](CRITICAL.md)

~~~sh
python -B certify.py
python -B replay.py
python -B critical.py
~~~

[증명] Allowing an energy-dependent band also yields the signed residual-overlap condition for some subfamilies at the actual cubic-order count rate, without requiring literal atoms in their spectral profiles. [Band selection and subfamily theorem](NEAR-CRITICAL.md) · [Signed-test check](signed_test.py)
