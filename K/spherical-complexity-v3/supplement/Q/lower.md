# Fixed-energy lower certificates in three and four angular bands

**[증명]** Write \(b=.3,\ g=\sqrt{.35},\ p=6,\ A=3.2,\ B=10.4\), let \(\rho\) denote the standard semicircle, and set \(t=\sqrt{2-x}\), \(y=t^2\). Use the same all-index local high-probability lower exponent \(S_-\), fixed-spectrum one-point formula and gate conventions as in [P's proof](../../sections/fixed-depths.tex). At each of three energies the following explicit spectra give a positive margin for every nonzero overlap in the normalized weighted second moment.

| \(E\) | \(S_-\) lower, three bands | \(S_-\) lower, four bands |
|---:|---:|---:|
| 1.60 | .06083513805905926079517 | .06083521705853983125104 |
| 1.63 | .04062632738097540021693 | .04062800340176744731489 |
| 1.66 | .01957284419973657620522 | .01957565125181155822820 |

**[구간산술 인증]** The rates are rounded down. [Six interval covers](../../certificates/verified.txt) and [independent calculation](../../certificates/verified.txt).

## The bound and the layer assignment

**[증명]** Use the density relative to the semicircle
\[
 f(x)=(1-\alpha)\frac{1-k}{y[(1-k)^2+ky]}
   +\alpha\sum_{j=1}^{n-1}\frac{w_j\,{\bf1}_{\{t\le T_j\}}}
                  {\rho(t\le T_j)},\qquad \sum_jw_j=1.
\]
The \(n-1\) distinct positive thresholds produce exactly \(n\) angular layers, including the outer complement. The continuous background is a normalized measure of mean \(1+k\) and variance \(1-k\) by the semicircle transform used in P. The coefficients are decimal rationals in [lower_trials.json](../../checks/Q/lower_trials.json). Shape parameters and improvements between rows are trial values. No optimizer over all such profiles or a replica breakpoint law is asserted. The conditional interpolation and its distinction from this trial are addressed in [the hierarchy note](../../sections/open.tex).

**[증명]** The marked one-point exponent is
\[
 J=\frac{1-\log(6b)}2+\Omega_B(6E-4ga)
   -\frac{(E-ga)^2}{2b}-\frac{.7\,v}{6b}
   +\frac12\int\log f\,d\rho,\quad a=\int x f\,d\rho,\quad
 v=\int (x-a)^2 f\,d\rho .
\]
The change of variable \(t\) gives \(d\rho=t^2\sqrt{4-t^2}\,dt/\pi\) on \([0,2]\). For \(f_0=(1-\alpha)(1-k)/[y((1-k)^2+ky)]\) the log integral is \(\log((1-\alpha)(1-k))-(1+k^2)/2\). On each inner interval add the integral of \(\log(1+(f-f_0)/f_0)\); the integrand extends across \(t=0\). The Arb checker uses analytic branch tests for all complex quadratures. All quadratures of cap masses, moments and log increments have radii below \(10^{-27}\). The independent calculation integrates \(f\,d\rho,x f\,d\rho,x^2 f\,d\rho\), the original log density and the Hessian potential in angular coordinates without using these moments or their factorization.

## A constrained angular dual

**[증명]** At equal limiting shell masses let \(X(x)\in[-1,1]\) denote the signed cross cosine in a spectral bin. Let \(q=\int fX\,d\rho\), \(J_i=\int y^i fX\,d\rho\), \(M_1^2=\int (yf)^2\,d\rho\), \(R=E+ga-4g\), \(c_1=4g|R|/b,\ c_2=4g^2/(6b),\ c_3=5c_2\). Restrict by symmetry to \(q\ge0\). The six certified trials have \(R>0\); this sign permits \(c_1J_1\) rather than \(c_1|J_1|\) in the following bound. The unconditioned pure-six jet estimate from [P](../../sections/fixed-depths.tex) uses the exact whitened off-diagonal bilinear form, an upper on the quadratic part of the log density ratio. Its angular integral at a given overlap has exponential rate at most
\[
 -\tfrac12\log(1-q^{10})+(R^2/b)q^6
 +q^5(c_1J_1+c_2J_2)+c_3q^4J_1^2+
 \tfrac12\int\log(1-X^2)\,d\rho .
\]
The determinant displayed here comes from the transverse jet covariance. The finite plane prefactor is subexponential on a compact overlap range inside \((-1,1)\).

**[증명]** Put \(\Lambda(q)=\tfrac12-c_3 M_1^2q^4\), and use \(J_1^2\le M_1^2\int X^2 d\rho\le -M_1^2\int\log(1-X^2)d\rho\). For any \(\gamma\ge0\) and \(\Lambda(q)>0\) the conditional angular excess is at most
\[
 -\tfrac12\log(1-q^{10})+(R^2/b)q^6-\gamma q
 +\int \psi_{\Lambda(q)}\big(f[\gamma+q^5(c_1y+c_2y^2)]\big)\,d\rho ,
\quad
 \psi_\lambda(h)=\sup_{|z|<1}\{hz+\lambda\log(1-z^2)\}.
\]
For \(h\ge0\), set \(s=\sqrt{\lambda^2+h^2}\); the optimizer is \(h/(\lambda+s)\) and \(\psi=h^2/(\lambda+s)-\lambda\log(1+h^2/[2\lambda(\lambda+s)])\). The function increases in \(h\ge0\) and decreases in \(\lambda\). The constrained signed bound incorporates where the correlations of energy and gradient can be large. Summing independent worst-case magnitudes earlier produces weaker trial rates.

**[구간산술 인증]** On a closed overlap box \([l,u]\subset[1/512,r]\), use \(u\) in every positive gain and use \(-\gamma l\). The tilts are proposals from quadrature and are converted to exact dyadics. Only the subsequent upper evaluation enters the proof. The spatial partition contains every cap jump, \(2^{-30}\), \(2\), and \(t=(1+j/m)2^h\), \(0\le j<m,-30\le h\le0\), with \(m=50\) or \(300\). In a cell \([a,b']\) take the upper density using the background at \(a\) plus the constant cap height of its interior, the polynomial gain at \(b'\) and upper mass \(\sqrt{4-a^2}(b'^3-a^3)/(3\pi)\). At the omitted first cell use \(\psi_\lambda(h)\le h\) and
\[
 \int_0^z f\,d\rho\le\frac2\pi\left(\frac{1-\alpha}{1-k}z+
            \max(f-f_0)\frac{z^3}3\right),\quad z=2^{-30}.
\]
The full upper on the compact overlap interval is below \(-10^{-17}\) for each trial. An intentionally stronger remote margin of \(-.002\) is rejected for each of the six trials by direct evaluation at the corresponding bridge.

**[증명]** Very small overlaps use \(f\le C/y\) with \(C=(1-\alpha)/(1-k)+\sum h_j T_j^2\), where \(h_j\) is the height of the \(j\)-th cap. Setting \(L^2=\int X^2d\rho\), the elementary split at \(y=L^{4/3}\) gives \(|q|\le Q L^{2/3}\), \(Q=C(2/\pi+\sqrt{2/\pi})\). On \(0<q\le1/512\), [P's small-overlap estimator](../../sections/fixed-depths.tex), \(M_2\le4M_1\), and \(-\log(1-q^{10})\le q^{10}/(1-q^{10})\) bound the density gain by \(0.49 L^2\). To justify the normalized \(1+o(1)\) prefactor down to overlaps vanishing with \(N\), first use K's partition-independent small radius and finite-bin Gaussian core for this fixed profile, then the strict compact inequalities just proved as in P. Discontinuous cap heights cause no mesh ambiguity after including their boundaries. For \(r\le |q|\le1\) use P's marked raw function \(\Delta(q;E,a)+2(F-J)\) and its polynomial near-diagonal distance cutoff; \(F\) is the unconditioned marked one-point rate. The whole remote interval has upper below \(-10^{-6}\). For fixed compact overlap ranges the bin/energy tolerances can be chosen below the fixed strict margins. To retain the exact bin density coefficient \((n_i-3)/(2N)\) one can slightly decrease the prefactor \(1/2\) in \(\Lambda\); the finite cover has strict slack and the resulting upper is continuous in that prefactor since \(\Lambda>0\), with integrable domination \(C f\). Diagonal and antipodal terms are exponentially small since \(J>0\). The normalized weighted count therefore has mean \(1-o(1)\), second moment at most \(1+o(1)\), and individual weights at most \(\exp[-N(J-\varepsilon)]\) in the successive local limits. This proves \(S_-\ge J\).

## A fixed-energy barrier to angular refinement alone

**[증명] [구간산술 인증]** At \(E=1.60\), take *any* limiting angular probability profile with fixed-typical-matrix one-point rate \(J\ge U-4\,10^{-8}\), including profiles with arbitrarily many bands. In the raw reciprocal-determinant pair integral with no additional Hessian or pure-disorder gates its excess exponent at the overlap \(q=.080\) exceeds \(2\,10^{-9}\). This is an obstruction for the indicated sufficient test, not an upper bound on the actual quenched complexity or on a nontrivially tensor-conditioned count. The printed KDK estimate at this energy lies above \(U-4\,10^{-8}\).

**[증명]** By [O's fixed-mean variational identity](../../sections/sixth-upper.tex) and its strict scalar concavity, the angular entropy loss relative to the optimizing direction at the profile mean is \(L\le\varepsilon=4\,10^{-8}\), and \(|a-a_*|\le\sqrt{2\varepsilon/\kappa}\) with \(\kappa=.5+g^2/b-(4g)^2/(2B)\). Score signs bracket \(a_*\) in \([1.473519,1.473520]\); the wider interval for \(a\) is in the certificate. For \(d=2-a,k=7d/9\) one has \(\alpha=1-d/(1-k)>.1074\), \(Q=(2-x)(1+k^2-kx)/d\ge .65(2-x)\). Let \(\ell=9\,10^{-6},\lambda=.49\ell\), \(m=\nu([2-\ell,2])\). Using \(Q-\lambda{\bf1}_{[-2,2-\ell)}\) in the entropy dual yields
\[
 m\ge .1074-\frac{2\varepsilon}\lambda-
 \frac{\lambda}{(1-\lambda/(.65\ell))\pi(.65)^2\sqrt{\ell}}
 >.08476022 .
\]
Indeed, on the complement of the band, expand \(\log(1-\lambda/Q)\ge-\lambda/Q-(\lambda/Q)^2/[2(1-r)]\), \(r=\lambda/(.65\ell)\), and use \(\int Q^{-2}d\rho\le 2/[\pi(.65)^2\sqrt{\ell}]\) there. The linear term uses \(\int Q^{-1}d\rho\le 1-\alpha\).

**[증명]** Prescribe cross cosine \(q/m\) in every bin inside the band and zero outside, first in open intervals, then with widths tending to zero. Its angular exponent cost is at most \(-\ell^{3/2}\log(1-(q/m)^2)/(3\pi)\). The limiting cross measure is nonnegative and supported in that band, so \(J_1,J_2\ge0\). Thus the linear Gaussian gain above is at least \(R^2q^6/b\). For the opposite inequality on the *inverse* correction let \(C\) be the off-diagonal operator in the two-jet whitened covariance \(I+C\), and \(s_1,s_2\) the whitened targets without their common \(\sqrt N\) scaling. The exact quadratic gain is at least \(s_1^\top C_{12}s_2-(\|C_{12}s_2\|^2+\|C_{12}^\top s_1\|^2)/(2(1-\|C\|))\). The determinant term is nonnegative. In the value and geodesic-plane coordinates, the cross entries are bounded by \(q^6,\sqrt6 q^5,5q^4\); the remaining transverse block is \(q^5 I\). The plane gradient target is at most \(Y=2g(2-a)q/[\sqrt{6b}\sqrt{1-q^2}]\) in magnitude since the cross measure is supported near 2. Each energy target is at most \(e=(E-g a_{\min})/\sqrt b\) and the squared transverse norm is at most \(16g^2/(6b)\), since \(v\le4\). The squared norm in the inverse correction is therefore bounded by
\[
 (q^6e+\sqrt6 q^5Y)^2+(\sqrt6q^5e+5q^4Y)^2+
 q^{10}\frac{16g^2}{6b}.
\]
The finite-bin approximation of the \(M,M^2\) cross moments is uniform by bounded spectral support, including an atom treated by its bin. Apply the marked joint density on this subfamily, then refine the bins.

**[구간산술 인증]** The resulting gain floor, inverse error ceiling and entropy ceiling give a net lower estimator in \((2.95113,2.95115)\,10^{-9}\). At the identical input the strengthened lower estimator threshold \(5\,10^{-9}\) fails. The uniform positive witness at \(q=.08\) directly violates the desired raw pair inequality \({\cal R}\le0\). An independent implementation uses interval arithmetic on a larger mark interval and confirms the same positive sign. [Arb proof inputs](../../checks/Q/lower_obstruction.py) · [Arb values](../../certificates/verified.txt) · [independent original covariance and quadratures](../../checks/Q/lower_independent.py)
