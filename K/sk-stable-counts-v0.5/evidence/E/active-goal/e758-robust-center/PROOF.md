# The central overlaps for the compact sextic at depth .758

[증명 / 구간산술 인증] For the compact field law and both scalar gates frozen below, the pair exponent is strictly below twice the one-state rate on \(0<|q|\le .01\). At \(q=0\) equality requires that both signed cross moments vanish and the row distribution in each sign block be the independent product. This statement concerns the central overlap interval. A lower for the typical count at .758 also needs estimates for the other overlaps and the passage from a pair bound to high probability.

[구간산술 인증] The support is \([.010,5.2504]\), \(m=1.516\), and the field density is proportional to \(\exp[-(h-.758)^2/2+\sum_{j=1}^6 c_j ((h-m)/.7)^j]\). The five fixed coefficients starting at degree two are \(-.12793372120103,.07343,-.01947,.004013,-.0004384\). The linear coefficient is the unique value with mean \(m\); its bracket has midpoint .24359201773771805 and radius \(10^{-12}\). The variance lies in \([.550049999997,.550050000003]\). The Rayleigh gate is \(a=-.098\) and the squared bond is \(t=.95853305785124\). The one-state rate is greater than .002603888664. [Canonical inputs](../e758-frame/shape-proof/law.json) · [Two quadrature enclosures](../e758-frame/shape-proof/single.log)

[증명] Write \(r=\sqrt v\), \(x=E[sU]=E[sV]\), \(y=E[sUV]\), where the tag-specific fields \(U,V\) are standardized in their own gauges. Outside the product the four-column geometry requires \(K=x^2/(1-q^2)\le1\) and \(|y+qK|\le1-K\). The proof uses the parity channel \(F(q,x,y)\) for the summed Rayleigh and length constraints, evaluated at \(\lambda=a(2/t-1)/2\), \(\eta=(1-1/t)/2\). The other channel is \(F(-q,-x,-y)\). The row contribution is as in the general Gaussian frame comparison. The quadratic entropy cost is \(x^2+y^2/2\). Including the row and gate quadratics and optimizing in \(x,y\) gives the coefficient
\[
 \frac{tv[v-(2-m)(2-a-t)][(2+m)(2+a-t)-v]}{8(2-t)\det(-G_{xy})}.
\]
Here \(G_{xy}\) is the two by two signed-field-moment block of the full quadratic. Both software implementations check its negative definiteness and complete squares before bounding the residual terms. The exact determinant identity and a local perturbation attaining the quadratic are given in the general derivation. [General parity formula and exact factorization](../e758-center/PROOF.md) · [Product-field frame comparison](../deep-center/GAUSSIAN.md)

[증명] Let \(H=\max(q,|x|,|y|)\), and write \((q,x,y)=H(z,X,Y)\) with \(q\ge0\). The unit box has five relevant faces. Reversal of the partner sign covers negative \(q\). On the central charts bound entropy using the signed linear test \(sH[X(U+V)+YUV]\) against the product of the field law with itself. Jensen's bound \(\log(1+w)\le w\) yields explicit error terms from the standardized moments. Moments through degree 49 used by the verifiers are enclosed by Gauss-Legendre panels with a complex Cauchy bound for the quadrature error. The degree-six log density is entire and the support is compact. The geometric rational remainder is bounded directly after division by \(H^2\). At the origin the canonical gates give the product rate, and zero row entropy forces both sign laws to be product.

[증명] For the complementary chart \(\max(|x|,|y|)\) above the chart cutoff, the Rayleigh-only Gaussian upper plus \(t-1-\log t\) bounds the two-gate excess. Two elementary row-entropy tests give \(D\ge x^2\) and \(D\ge y^2/[2(1+E U^4)]\). For the former, the sum of the two marginal relative entropies conditioned on the sign is a lower for \(D\) when the full marginals are prescribed. The Bernoulli Pinsker inequality applied to the sign posterior yields at least \(x^2/2\) from each marginal by Cauchy-Schwarz and \(E U^2=1\). For the latter, apply Cauchy-Schwarz to the difference of expectations of \(sUV\) after factoring densities into the sum and difference of their square roots. The squared Hellinger distance in the convention \(\int(\sqrt p-\sqrt p_0)^2\) is at most \(D\), and \(E_P U^2V^2\le E U^4\). The unrestricted entropy tests with actual exponential moment pressures cover the remaining boxes. The fourth moment here is approximately 3.2581365893 and is recomputed from this specific sextic in each checker.

## Two covers

[구간산술 인증] The primary checker encloses the fourth derivative of the even two-channel gate on each real radial segment by interval Taylor arithmetic. The chart cutoff is .08. For the complementary chart it expands the pressure of \(\alpha(U+V)+\beta UV\) jointly in powers through degree 31 with a degree-32 exponential remainder. On the five central faces it visited 639 nodes, certifying 238 leaves and excluding 84 outside the overlap window. The largest accepted upper after division by \(H^2\) was below -.00001435048. For the remaining field coordinates it visited 380 nodes, certifying 117 leaves by elementary entropy and 75 by tilted pressure, and excluding 2 infeasible leaves. The largest tilted-plane upper was below -.00012424482. [Moment enclosure](rows.py) · [Primary cover](cover.py) · [Log](cover.log)

[증명] The alternate checker uses cutoff .075 and an independent remainder for the gate. On the complex disk \(|w|\le1/2\), the elementary denominators of \(F(wz,wX,wY)\) stay away from zero on all five charts, and its magnitude is at most .474. For example \(|1+wz|\ge1/2\), the residual channel length has magnitude at most 2, and \(4|\eta|\cdot2<1\). The code uses these bounds term by term including the convergent power series bound for the complex logarithm. It sums even coefficients up to degree ten at the origin. Cauchy's coefficient inequality bounds the tail after division by \(H^2\) by \(2(.474)2^{12}H^{10}/(1-4H^2)\). The row error sums sign-sensitive degrees up to thirteen with a degree-fourteen remainder. The complementary pressure checker uses
\[
 E e^{\alpha(U+V)+\beta UV}=\sum_{k\ge0}\frac{\beta^k}{k!}\,(E[U^k e^{\alpha U}])^2.
\]
It bounds the two scalar remainder operations separately, through degrees 25 and 23, and uses another node set for the one-dimensional integrals. The radial upper, chart split, lower-degree row bound, pressure representation, subdivision and tilt grid thus differ across the two runs.

[구간산술 인증] The alternate cover visited 585 central nodes with 232 accepting leaves and 63 exterior leaves. The largest normalized upper was below -.00001700759. Its 428-node complementary cover accepted 113 elementary leaves and 98 tilted leaves and excluded 7 infeasible cells. Its largest tilted upper was below -.0000479480. Both checkers assert their respective counts. [Alternate checker](cauchy.py) · [Log](cauchy.log)

[구간산술 인증 / 수치만] The optimized central coefficient is \(-.0005173829\pm 6.11\cdot10^{-11}\). Replacing only the bond by \(t=1\) or \(1.015\) gives coefficients greater than .00776 and .01145 respectively, so the same central nonpositivity test fails in the altered models. The attainable row perturbation and channel product saddle from the general derivation justify the sign test. A separate Cartesian GOE regression at the midpoint variance gives -.0005173828586203859 and reproduces both opposite-sign controls. [Arb calculation](curvature.py) · [Directed comparisons](curvature.log) · [Cartesian regression](frame_replay.py) · [Numerical replay](frame.log)

Run with python-flint and mpmath in the same environment, from this directory.

~~~sh
python3 -B curvature.py
python3 -B cover.py
python3 -B cauchy.py
python3 -B frame_replay.py
~~~

## Translation throughout [.7578,.758]

[증명] At \(e'\in[.7578,.758]\) put \(\epsilon=2(.758-e')\), translate both fields and both physical support endpoints downward by \(\epsilon\), and keep \(v,a,t\) fixed. The entire distribution of the standardized field stays fixed, including all its moments and support bounds. Every term depending on \(m\) in the Gaussian numerator and both gate channels is evaluated at \(m'=2e'\). The empirical entropy tests are exactly the same. The one-state rate is \(J(e')=J(.758)+.758^2-e'^2\) and the translated lower support is at least .0096. The two range checkers substitute the full interval \(m'\in[1.5156,1.516]\) in those expressions before evaluating the chart and exterior bounds.

[구간산술 인증] The primary interval cover visited 831 central nodes, accepted 296 leaves and removed 122 outside the stated overlap range. At every accepted central point with \(H>0\) the pair excess is below \(-.00001082304H^2\). Its 380 exterior nodes gave 117 elementary leaves, 75 tilted leaves and 2 infeasible leaves. The largest accepted tilted upper was below -.00012419916. The alternate method used 717 central nodes with 278 accepting and 83 exterior leaves; its normalized upper was below -.00000735355. Among its 428 complementary nodes there were 113 elementary, 98 tilted and 7 infeasible leaves, with largest tilted upper below -.00004790619. Each replay asserts all these counts. The main certificate uses the full interval, with products of interval coefficients conservatively losing some cancellation. Evaluating the factored curvature separately on 32 mean slabs gives the tighter uniform interval \([-.000679766,-.0005173801]\). [Primary uniform cover](translated.log) · [Alternate uniform cover](cauchy-translated.log) · [Curvature and signed controls](signs.log)

[증명 / 구간산술 인증] Two finite signed witnesses check discrimination after altering the bond. Keep the true compact row law at each translated depth. Set \(q=\pm.001\), \(x=qX,y=qY\), and choose the row density in each sign block relative to the product as \(1+[(s-q)/(1-q^2)][x(U+V)+yUV]\). It is positive on the whole compact support, has mass one, supplies the prescribed signed cross moments and recovers the product law on averaging over the signs. Write the bracketed density perturbation as \(T\). Its entropy has a fourth-order upper from the polynomial \(T+T^2/2-T^3/6+T^4/12\), with an error at most \(E T^2\,\|T\|_\infty^3/[20(1-\|T\|_\infty)]\). The moment bounds enclose both signs directly. The two free cross-frame entries are taken from the difference of the canonical parity-channel means and squared lengths. Inserting them back into the exact conditional Gaussian cost imposes both physical gates, with positive residual lengths verified on every cell. They need not optimize the cost. [Conditional parity cost at specified cross entries](../e758-center/FRAME.md)

[구간산술 인증] With only the bond changed to 1, set \((X,Y)=(.681309312,.455385610)\). For each of \(q=-.001,.001\) and every depth in the translated interval the feasible pair functional exceeds the product by more than \(7.55\cdot10^{-9}\). With bond 1.015 use \((.694054477,.468270653)\); for both signs the excess is then above \(1.1230\cdot10^{-8}\). These are lower evaluations of explicit competitors, so a nonpositive comparison fails for the altered input. [Signed witness program](signs.py) · [Directed outputs](signs.log)

~~~sh
python3 -B cover.py --translated
python3 -B cauchy.py --translated
python3 -B signs.py
~~~

[구간산술 인증] The same two covers also hold uniformly on the upward translation \(.758\le e'\le.75805\). The physical field support and its mean shift together by \(2(e'-.758)\); the standardized row stays fixed. The two checkers insert the complete interval \([1.516,1.5161]\) into every occurrence of the Gaussian field mean. The primary central cover has 681 nodes (251 accepting and 92 outside), with the worst upper below \(-.00001227449 H^2\). The alternate central cover has 629 nodes (244 accepting and 73 outside), with the worst upper below \(-.00001395151 H^2\). Their 380 and 428 outer nodes also pass. The altered-bond signs and all counts are asserted in both runs. [Primary](up.log) · [Alternate](cauchy-up.log)

~~~sh
python3 -B cover.py --up
python3 -B cauchy.py --up
~~~
