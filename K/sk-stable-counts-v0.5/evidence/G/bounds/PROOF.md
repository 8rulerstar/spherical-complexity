# Interval tests of the SK stationary equations

[구간산술 인증] We use natural logarithms, energy depth \(e=-f\), and the normalization \(\operatorname{Var}J_{ij}=1/n\). Two stationary values of the full zero-temperature, BRST-breaking two-group 1RSB equations can be compared to the discrete one-flip bounds. One test fixes the depth exactly. The second fixes the rational Legendre variable \(y\). The primary formulas are Appendix F, (F14) through (F20) in the PDF and (119) through (125) in the HTML rendering. [De Chirico and Leuzzi, Appendix F](https://arxiv.org/html/2609.04006v2#A6)

| Input | Certified depth | Certified 1RSB complexity | Upper bound on the discrete count exponent |
|---|---:|---:|---:|
| \(e=763/1000\) | exactly .763 | (.0077373384394, .0077373384396) | .003560241862917809 |
| \(y=7/2\) | (.76414515841792, .76414515841794) | (.0039566665931, .0039566665933) | 0 |

[구간산술 인증] A separate six-equation test fixes complexity as the sixth residual. For every target complexity in \([-10^{-21},10^{-21}]\), the same fixed-point map has contraction and inclusion ratio below .006331. The fixed point varies continuously with its target because the map is uniformly contractive and depends continuously on that target. The whole segment has depth in (.76520354082566, .76520354082568). At target zero its parameters satisfy \(q=.87527660661867539\) and \(y=4.01330140190732136\) up to \(1.1\times10^{-16}\). PDF Table II, complete zero-temperature row, gives .765203540763, 4.01330096717 and .1247234066 for depth, \(y\) and \(1-q\). Our computed root minus these finite-print numerical estimates lies in \((6.266,6.268)10^{-11}\), \((4.34737320,4.34737322)10^{-7}\) and \((-1.3218676,-1.3218674)10^{-8}\), respectively. The positive target \(\Sigma=10^{-21}\) on this arc is strictly positive by its defining equation. Its depth exceeds the certified depth ceiling by more than .00203, directly testing the continuation through the zero reported in Table I. The zero itself has complexity zero under both interpretations. [Endpoint certificate](endpoint.log) · [Table II](https://arxiv.org/pdf/2609.04006v2#page=18)

[구간산술 인증] The unbroken replica-symmetric saddle of the hard-spin continuation at the same exact depth .763 gives (.01516993916475, .01516993916477). Its excess over the point upper exceeds .01160969730182. The independent hard-spin parameterization and the \(m=0\) limit of the two-group equations give the same root under the change of variables in the [hard-spin action](../bray/LANDAU.md). The complete 1RSB breakpoint is positive in the other test.

[구간산술 인증] Both target-depth tests use the same contraction on every \(|e-.763|\le 10^{-21}\). Only the last residual depends on the target depth. The script adds this whole interval to the last residual before re-evaluating the contraction. The universal energy-shell bound is below .0040 throughout that interval. The sharper .003560241862917809 is invoked only at its exact center. These intervals certify local branches. Branch selection all the way back to the transition remains a numerical inference.

[증명] At the interior point \(.763<P_{\rm SK}\), the pointwise upper bound from the local count manuscript gives an excess greater than .0041770965765. An additional comparison uses only its universal entire-energy-shell upper bound \(\{3(P_{\rm SK}-e)/2\}^{2/3}\) and the independent directed ceiling on \(P_{\rm SK}\). The second row is above that ceiling. Every sufficiently small fixed energy window around its entire depth interval has zero spin configurations with probability tending to one. Both conclusions apply to \(n^{-1}\log(1+Y_n)\) with the energy width reduced after the size limit. [Pointwise upper](../../E/active-goal/comparison/table.csv) · [Ground ceiling](../../E/active-goal/ground-lower/ground-fourier-22.log) · [Ground floor](../../E/active-goal/ground-lower/GROUND-FLOOR.md) · [Energy-shell estimate](../../E/active-goal/ground-lower/LOW_T.md)

[물리] The certificate isolates the roots near the numerical continuation of the published two-group saddle. The connection of this root branch to its bifurcation is numerical. The physical functional counts marginal classical TAP states. The discrete observable counts spin configurations obeying \(s_i(Js)_i\ge0\) at all sites. Applying these specific stationary values as an exact formula for the discrete exponent violates the bounds above. A statement about the exact TAP exponent itself would require an exponential-scale identification of the two observables with the indicated order of limits.

## Integral and bounded tails

[증명] Write \((q,k,l,b,m)=(l_{Q_1},k_A,k_{A_1},\sqrt{w_{C_1}-l^2/q},m_1)\), \(d=1-q\), \(c=b^2+l^2/q\). Here \(b\) denotes a Gaussian coefficient in this section only. Introduce independent standard normals \(a,t\), \(w=\sqrt q\,a\), \(v=la/\sqrt q+bt\), \(h_0=y+(k-l)/d\), \(u_\pm=(dh_0\pm w)/\sqrt d\). Set
\[
Z_\pm=\exp(dh_0^2/2\pm(yw+v))\Phi(u_\pm),\quad L=\log(Z_++Z_-),\quad P_\pm=Z_\pm e^{-L}.
\]
Let \(s=P_+-P_-\), let \(h_\pm=\sqrt d\{u_\pm+\phi(u_\pm)/\Phi(u_\pm)\}\), let \(h=P_+h_++P_-h_-\), and put \(B=P_+h_+-P_-h_--w-(k-l)s\). The seven integrals in code are
\[
I=E\left[e^{mL}(1,s^2,h-ws,Bs,B^2,L,h)\right].
\]
Their integrands are invariant under simultaneous negation of both normals. We double the positive \(a\)-half, retaining both signs of \(t\). We divide \(Z_++Z_-\) by \(\exp(dh_0^2/2+yw+v)\) before evaluation. This avoids evaluating any inverse Gaussian tail. Gaussian integrals outside \([0,18]\times[-18,18]\) and their real parameter derivatives are enclosed by \(10^{-50}\); for the parameter \(b\), use \(\partial_b=2b\partial_{b^2}\) and \(2b<1\) on the tested boxes. [Tail lemma](../tail/PROOF.md)

[증명] Denote the six normalized integrals after the normalization by \(\langle\cdot\rangle\) and put \(\psi=m^{-1}\log I_0\). The five residuals are
\[
\langle s^2\rangle-q,\quad (\langle h-ws\rangle-k+l)/d-y-k,\quad \langle Bs\rangle/d-yq-l,\quad \langle B^2\rangle/d^2-2yl-y^2q-c,
\]
\[
(\langle L\rangle-\psi)/m-(l^2+qc+2yql+y^2q^2/2)/2.
\]
The depth and complexity are
\[
e=-k+\langle h\rangle-y/2+(1-m)(ql+yq^2/2),\quad
\Sigma=-k^2/2-(k-l)^2/(2d)-c/2-y\langle h\rangle+y^2/4+(1-m)(l^2+qc-y^2q^2/2)/2+\psi .
\]
For fixed depth add \(e-e_{\rm target}\) as a sixth residual and vary \(y\). For unbroken replica symmetry within the two-group action, set \(m=0\), use \(\psi=E L\), and omit the breakpoint equation. BRST and the replica symmetry specifying \(m\) are distinct. [Hard-spin RS construction](../bray/LANDAU.md)

## Analytic quadrature and root certificate

[증명] On subrectangles of the truncated normal domain use a tensor Gauss-Legendre rule of order 54 with Arb-enclosed nodes and positive weights. Enclose the Bernstein ellipse with parameter 2 independently on each coordinate by the rectangle with semiaxes \(5/4,3/4\) in units of the half-length. The complex CDF enclosure expands the range of \(\Phi(x)\) on the real axis by the vertical integral bound \(|y|\exp((y^2-x^2)/2)/\sqrt{2\pi}\) at \(x+iy\). Each rectangle also includes a complex polydisc of radius .002 around the proposed parameters, including \(y\). The real part of the normalized complex denominator is verified positive; adaptive subdivision precedes evaluation whenever this check fails. This certifies the analytic branch of the logarithm. The unnormalized complex integrands have finite bounds \(M_i\) on these domains.

[증명] For a function analytic and bounded by \(M\) on an ellipse of parameter 2, its Chebyshev coefficient of degree \(j\ge1\) has magnitude at most \(2M2^{-j}\), by the Laurent expansion after the Joukowski substitution. The polynomial truncated at degree \(2N-1\) thus has supremum error at most \(2M2^{1-2N}\) on the segment. Exactness on the polynomial and positivity of both integration operators bound the tensor error by \(8\,\mathrm{area}\, M 2^{1-2N}\). Summing outward over rectangles proves the printed integral errors. A second supremum calculation on real integration coordinates with complex parameters gives \(M_i^{\rm int}\) for the modulus of the whole truncated integral on the parameter polydisc.

[증명] Set \(h=10^{-10}\) and use centered differences on each coordinate. Cauchy's coefficient estimates at radius \(R=.001\) put the difference from the corresponding derivative of the truncated integral below
\[
 M_i^{\rm int}h^2/[R^3(1-(h/R)^2)].
\]
Every mixed second parameter derivative is at most \(2M_i^{\rm int}/R^2\) there. Including the real omitted tails gives an interval Jacobian over a root cube of radius \(10^{-16}\). Root center refinements are checked smaller than \(R/4\), keeping each verification polydisc within the complex bounds. The raw integral value over that cube is enclosed using the resulting gradient bounds and the mean value formula. Pointwise substitutions and forward interval differentiation then enclose the nonlinear residual Jacobian and the two observables.

[증명] For an exact center \(c_0\) and cube radius \(r\), let \(A\) be the inverse of the midpoint Jacobian and let \([J]\) enclose all Jacobians on the cube. We test
\[
  \max_i \left(|(AF(c_0))_i|+r\sum_j |(I-A[J])_{ij}|\right)/r<1.
\]
This proves that \(x\mapsto x-AF(x)\) is a strict contraction into the cube. Its unique fixed point solves all equations there since \(A\) is invertible. Each test is rerun with \(10^{-5}\) added to the overlap equation at the same center. The recalculated inclusion ratio then exceeds one. The independent check differentiates the original scalar potential in (F3) numerically, with an adaptive quadrature in \(a\) and Gauss-Hermite quadrature in \(t\). It also moves \(k\) and recalculates a nonzero stationarity residual. [Arb quadrature](quadrature.py) · [Root verifier](saddle.py) · [Independent scalar potential](independent.py)

[구간산술 인증] The printed enclosures for \(e=.763\) include the output of (F19) at the root cube. Exact equality to .763 follows from the sixth equation, independent of this enclosure's width. Input from the C numerical solver or the hard-spin RS code is used for proposals only. The certificates and residual mutations are reproducible from this directory.

```sh
python -B saddle.py sub
python -B saddle.py super
python -B saddle.py rs
python -B saddle.py endpoint
python -B independent.py
python -B collect.py
```
