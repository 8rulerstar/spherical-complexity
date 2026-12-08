# Testing the scalar angular bound with a common upper spectral band

[증명] Let \(\bar s(e)\) denote the local upper typical exponent of the stable-state count and \(U\) the scalar functional \(\Sigma-\inf_v(K_e+f)\) of [E, spectral/PROOF.md](../../E/active-goal/spectral/PROOF.md). For each of the following depths, \(\bar s(e)\le U(e)-g\). The system size tends to infinity at fixed energy window before the window shrinks. The same upper holds for the local upper of \(n^{-1}E\log(1+Z)\).

[구간산술 인증] Numbers in the third column are rounded upward. The two covers use distinct spectral-saddle equations, cosine evaluations and subdivisions. The final column is a downward-rounded rate of failure of the common-band event, also an obstruction to saturation by a raw second moment on a fixed typical spectrum as shown below.

| Depth | Proved decrement \(g\) | Upper on \(\bar s\) | Leaves, complex / real | Common-event failure rate per spin, at least |
|---:|---:|---:|---:|---:|
| .675 | .00000000010 | .122972582513963209 | 40,171 / 19,131 | \(9.47\,10^{-13}\) |
| .68 | .0000000080 | .118696199487013299 | 14,170 / 10,431 | \(4.37\,10^{-11}\) |
| .69 | .00000025 | .109780136533950640 | 7,023 / 4,667 | \(3.64\,10^{-9}\) |
| .70 | .0000017 | .100314253448659729 | 3,595 / 3,417 | \(1.72\,10^{-8}\) |
| .72 | .000018 | .079411981536354710 | 2,686 / 3,181 | \(3.79\,10^{-7}\) |

## Audit of the strict inequality on the full depth interval

[증명] Fix a typical deterministic GOE spectrum with semicircle limit \(\sigma\) and extremes tending to \(\pm2\). Conditional on its eigenvalues its eigenbasis is orthogonal Haar. Put \(m=2e,\ d=2-m\). Throughout \(e_c<e\le P\), the unconstrained row variance \(V\) exceeds \(d\), and \(V<2d,\ m>4/\pi,\ U>0\) (the latter three have directed bounds on an enclosing interval). The mean-constrained variance rate \(K_e(v)\) is convex, has its sole minimum at \(V\), and is strictly convex from \(d\) to \(V\). One verifies the last assertion by varying the precision of the positive truncated normal at fixed mean, since the negative variance derivative is half a strictly positive covariance Schur complement. On \(v<2d\) the additional cost \(f((v/d-1)_+)\) is convex, with zero derivative at \(d\) and strictly positive derivative at \(V\). For \(v\ge2d\), \(f(1)>f(V/d-1)\). The combined cost has its unique minimizer \(v_*\in(d,V)\). These arguments apply to the original capped definition of \(U\). [E, whole-depth parameter checks](../../E/active-goal/band-sectors/variance.py) · [Certification](../../E/active-goal/band-sectors/variance.log)

[증명] The directional measure minimizing the fixed-\(v_*\) cost has a strictly positive atom \(p_*=(v_*/d-1)/(v_*/d-1+d)\) at the upper edge. Let \(H\) be the unique positive truncated normal with mean \(m\) and variance \(v_*\). As a fixed upper band narrows, the entries of the tagged spin's normalized band projection, tested by an even observable, have the proposed single-state law
\[
Y=\sqrt{p_*}\,S[1+d(H-m)/v_*]+\sqrt{1-p_*(1+d^2/v_*)}\,G
\]
with independent fair sign \(S\) and standard normal \(G\). This law cannot be standard Gaussian. Indeed the symmetrized truncated normal has density jumps at the two reflected distinct cutoffs unless \(1-dm/v_*=0\). In that exceptional case, Gaussianity requires the underlying truncated normal to be half-normal. Its variance would then be both \(dm\) and \(m^2(\pi/2-1)\), forcing \(m=4/\pi\). Deconvolution by the independent Gaussian residual preserves the non-Gaussianity. Some finite cosine frequency therefore separates the candidate from a standard Gaussian.

[증명] At any fixed tolerance, a sufficiently narrow band has small enough rank that, with exponentially high probability, *every* unit vector in it passes the Gaussian cosine test. A spherical net costs \(O(\sigma(B)\log(1/r))\) per spin at fixed net radius \(r\); the one-direction failure has a fixed exponential cost by its iid normalized Gaussian representation. For fixed \(e\), choose the tolerance smaller than the separating discrepancy, then choose the band, then the profile neighborhoods. The discrepancy persists on neighborhoods of the unique extremizer. Generating the field row and the residual by orthogonalized iid Gaussian columns there forces a strictly positive additional cost. Outside those neighborhoods the scalar variance or spectral rate already has a strict gap by uniqueness and compactness. The latter follows from lower semicontinuity of \(\tfrac12 D(\sigma\Vert\nu)\) on measures on the bounded spectrum and from the strictly exposed moment-constrained field law. The compactness argument is used after delimiting a variance neighborhood so the field angular rate is continuous there. The same disorder event works for every spin sign gauge because cosine is even. Adding an independent small GOE diagonal, relaxing the margins, and finally shrinking the relaxation transfers the upper to the hollow SK model. Thus \(\bar s(e)<U(e)\) everywhere on \(e_c<e\le P\). This rules out any positive-length right interval of equality starting at \(e_c\), even though their leading cubic deficits agree. The scalar upper's obstruction occurs already at the level of a single spin's projection into a common subspace. An asserted competing maximum of an explicit pair exponent at a specified overlap would require a different calculation. [Original disintegration and transfer](../../E/active-goal/directions/PROOF.md) · [Whole-depth argument](../../E/active-goal/band-sectors/PROOF.md)

## A quantitative fixed-spectrum test

[증명] Use a band \(B=[2-b,\infty)\), normalized mass \(p\) of the tagged spin there and \(h=E_\nu[\lambda\mid B]-m\in[d-b,d]\). The conditional mean projected along the field has the form \(Y=\sqrt p[1+h(H-m)/v]+cG\), \(c^2=1-p(1+h^2/v)\). Here \(H\) in the probability bound is the truncated normal at the scalar saddle, with density proportional to \(\exp[-aH^2/2+t\sqrt a\,H]\) on \(H\ge0\). A change of one-row law on the actual mean/variance shell at \(m,v\) gives its density-ratio cost as a linear function of these moments. Its expectation as a trial distribution uses \(v_*\). This distinction permits its use at a hypothesized \(v\ne v_*\).

[증명] At frequency \(k=2\) require \(n^{-1}\sum_i\cos(k\sqrt n\,z_i)\ge c_0\) for every band direction. Denote this event by \(\mathcal G\). Given its rank upper \(2b^{3/2}n/(3\pi)+o(n)\), a net of radius \(r\) and a spherical norm tilt \(\gamma\) yield
\[
 \limsup n^{-1}\log P(\mathcal G^c)\le
 -\gamma-\tfrac12\log(1-2\gamma)-\tau M+
 \tfrac14 W(e^{2\tau}-1-2\tau)
 +\tau[c_0+(k+k^2)(1.001r)^2/2]
 +\frac{2b^{3/2}}{3\pi}\log(1+2/r).
\]
Here \(V_g=(1-2\gamma)^{-1}, M=\exp(-k^2V_g/2)\), and \(W=(1+\exp(-2k^2V_g))/2-M^2\). Use the Laplace transform of a bounded centered cosine, and the vanishing tangent derivative at the minimizing band direction. The angular displacement of the nearest net point is at most \(2\arcsin(r/2)\), certified below \(1.001r\). The proof takes the width of the typical norm shell to zero after fixing the constants. Each right-hand side is strictly negative, while the same computation with \(c_0=e^{-k^2/2}\) is strictly positive. [Hypotheses and norm tilt derivation](../../E/active-goal/band-upper/PROOF.md) · [All rational trial constants](parameters.csv)

[증명] The rate below \(U\) is bounded below by a sum of three nonnegative costs. The convex supporting-line gap for \(f\), with \(u_*=v_*/d-1\), gives on the working variance interval
\[
 L_v\ge\tfrac14(1-\min(v/d,v_*/d)^{-2})[(v-v_*)/d]^2 .
\]
Outside this interval the exact supporting-line gap increases away from the saddle for \(v\le2d\). For \(v\ge2d\) the comparison \(\Sigma-f(1)<U-g\) is checked directly. On the working interval put \(r_0=m-v/d\in(0,1)\), \(P(x)=(2-x)(1+r_0^2-r_0x)/d\), \(\theta=b(1-r_0)^2/d\), \(p_v=1-d/(1-r_0)\) and \(R=d\sqrt{b(4-b)}/[\pi((1-r_0)^2+r_0b)]\). The change in directional spectral entropy is \(\tfrac12 D(\sigma\Vert P\nu)\). Its test \(1-\theta\mathbf 1_{B^c}/P\) yields
\[
 L_s\ge\tfrac12[\theta(p_v+R-p)+\tfrac12\theta^2(1-p)^2-
             2b^{3/2}(1+2\log2)/(3\pi)]_+.
\]
The endpoint test is taken by limit from smaller tilts. Splitting a mass at the cut to the two band pieces preserves the inequality. Conditional on both tagged spectral pieces, orthogonalize the row and residual columns, keeping exact means and norms with arbitrarily thin Gaussian shells. The common cosine event costs additionally
\[
 L_r\ge\tfrac12[c_0-E\cos(kY)]_+^2
\]
by Hoeffding's bound for a variable in \([-1,1]\), including the shell change at vanishing error. Enforcing the angular cosine on iid rows before undoing the density tilt gives this loss jointly with the row entropy. When \(p=0\) only \(L_v+L_s\) is needed. These conditional costs add. One can choose finitely many neighborhoods in the compact macro domain before shrinking energy, spectral and diagonal tolerances. [Spectral inequality and conditional row law](../../E/active-goal/band-upper/PROOF.md)

[구간산술 인증] One checker computes \(E\cos(kY)\) by the complex CDF of a truncated normal. The alternative solves the primal variance/mean equations by eliminating one unknown: at \(v=d(1+u)\), \(a=1+u^2/v\), the Mills ratio is \(\ell=(1-av)/(m\sqrt a)\) and location \(t=m\sqrt a-\ell\). It encloses the unique zero of \(\ell\Phi(t)-\phi(t)\). To compute the row test, let \(W_0=1+h(H-m)/v\), with untruncated location \(A\), scale \(s\) and left cutoff \(l\). Its moments obey \(M_j=AM_{j-1}+(j-1)s^2 M_{j-2}+s\ell l^{j-1}\) by integration by parts. The Taylor polynomials of degrees 22 and 24 enclose \(\cos x\) globally. This follows from \(1-\cos x\ge0\) by successive double integrations from zero. Thus the upper endpoint for the conditional cosine is obtained by Horner evaluation on the interval in \(p\), using these real moments and the residual Gaussian factor. Both checkers enclose the full rectangle in \((v,p)\) and entire range of \(h\); each asserts its leaf count, exact total tiled area and failed shifted threshold. At .72 the two tests at \(v=.67200616,p=.25623396,h=.56\) observe respectively .0000216646443491684 and .000021669335347 in their loss estimators. Both reject a proposed .000025 floor on the estimators. They use different supporting-line lower bounds, so their precise point values can differ. [Complex cover](checked.log) · [Independent real-polynomial cover](independent.log)

## Consequence for a raw second-moment attempt

[증명] On a fixed typical spectrum take any nonnegative count \(Y_n\) of an actual subfamily of the admissible spins (so \(Y_n\le Z_n\)) with annealed exponent approaching \(U(e)\). For instance, at the scalar-saturating field and directional profiles take the iterated limit of open tolerances, where the one-body lower follows by the scalar Dirichlet-bin and angular-shell lower. At the five tabulated depths the preceding proof bounds \(E[Y_n\mathbf1_{\mathcal G}]\le \exp[n(U-g+o(1))]\) in the iterated sense. Therefore if \(E Y_n\) has rate greater than \(U-g\) by a fixed positive slack, \(E[Y_n\mathbf1_{\mathcal G^c}]/E Y_n\to1\). Cauchy-Schwarz gives
\[
 \frac{E Y_n^2}{(E Y_n)^2}
 \ \ge\ \frac{( E[Y_n\mathbf1_{\mathcal G^c}]/E Y_n)^2}{P(\mathcal G^c)} .
\]
Window tolerances may be chosen small before this estimate because both \(g\) and the margin in the common-event exponent are strictly positive at fixed energy. Its normalized logarithm therefore has a positive lower limit, at least the last column of the table. This precludes even a subexponential raw second-moment ratio for such a subfamily. The test applies directly under conditional real Haar eigenvectors. An unbounded likelihood-ratio weight on a spin is a different random variable and does not satisfy \(Y_n\le Z_n\) automatically. The argument gives no overlap location for the contributing pairs and does not determine the true complexity.

## Reproduction

[구간산술 인증] Execute with Python, python-flint and assertions enabled. The primary checker reads the earlier directed scalar upper. The second uses a separate one-dimensional saddle and a real polynomial for the angular rate. The floating design script searches for bandwidths and parameters and is not needed to sign the comparisons.

~~~sh
python -B certify.py
python -B recheck.py
~~~
