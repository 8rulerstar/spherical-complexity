# Monitoring the signed residual at .758

[증명] Conditional on the fields of a single spin with positive variance and on its two scalar gates, the unit residual direction is uniform on the orthogonal complement of the spin and its standardized field. In the aligned site coordinates these directions are \(1\) and \(U=(H-m)/\sqrt v\). To generate this residual, take independent standard normals, subtract the two scalar orthogonal projections and normalize the resulting vector. The two projection coefficients tend to zero in probability; the scale tends to one. Since \(U\) is bounded, the empirical joint law of the field and the residual entries scaled by \(\sqrt n\) consequently converges to \(\mu\otimes N(0,1)\). In particular any finite test \(F(H)Z\) with bounded \(F\) has zero limiting target at no exponential one-spin cost. Piecewise constant \(F\) is allowed if its finitely many discontinuities have zero \(\mu\) mass.

[증명] For the [specified feasible q=.97 pair](../e758-middle/PROOF.md), retain its exact row law and its two certified channel diagonals \(\ell_i\) and outside squared lengths \(V_i\). Index parity by \(j=\pm1\) and the overlap sign by \(s\). Write \(L_j=D_j+\ell_j\), using \(B_j,D_j,\alpha_j,R_j\) of the [conditional norm calculation](../second-residual/PROOF.md). Given \((U,V,s)\), the conditional drift of the scaled signed residual of replica one is
\[
 z_s=\frac1{\sqrt\tau}\left[
 \frac{B_s-\alpha_s L_s}{\sqrt{1+s q}}-\sqrt v+
 \big((L_++L_-)/2-a\big)U+s(L_+-L_-)V/2\right].
\]
The remaining noise comes from two spherical column vectors. For a uniformly chosen site its asymptotic Gaussian variance is \(\gamma=\sum_j R_j V_j/(2\tau)\), as the four frame vectors are delocalized. Finite sets of sites have the corresponding isotropic Gaussian limit.

[증명] Use one real bounded \(F\) on both spins, and add the two empirical residual tests. The resulting conditional mean is \(2E[F(U)z_s]\). Put \(T_j=F(U)+jsF(V)\), \(a_j=(1+js)/\sqrt{2(1+jq)}\), \(b_j=(U+jsV)/\sqrt2\), and write \(\langle\, ,\,\rangle\) for expectation under the signed row law. The normalized squared projected length of the test in parity \(j\) is
\[
 h_j=E T_j^2-\langle T_j,a_j\rangle^2-
 \frac{(\langle T_j,b_j\rangle-\alpha_j\langle T_j,a_j\rangle)^2}{R_j}.
\]
The two other frame components have zero dot products by row exchange symmetry. A fixed projection of a uniform unit sphere vector in dimension \(d\) has even moments \((2k-1)!!/[d(d+2)\cdots(d+2k-2)]\). Its moment generating function is bounded by that of the centered normal of the same variance, by termwise comparison. Without conditioning further on the outside column angle, the two outside spherical vectors are independent. Thus enforcing a vanishing sum of the two tests incurs the lower bound on extra cost
\[
 \frac{(2E[F(U)z_s])^2}{2\sum_j R_j V_j h_j/(2\tau)} .
\]
The same upper on the probability applies if the column angle is also gated. Finite rank changes \(d=n-4\) and the resulting \(1+O(1/n)\) variance factor has no effect on this rate.

[구간산술 인증] For the explicit 512-cell trial function, the sum of conditional means is \(.000192584\pm2.67\cdot10^{-10}\), the angular variance coefficient is \(.0001925838\pm3.05\cdot10^{-11}\), and the additional cost lower is \(.0000962919\pm9.69\cdot10^{-11}\). The squared norm of the conditional mean projected onto the 512 bin indicators is \(.00012217801\pm4.30\cdot10^{-12}\). The unmonitored excess of this feasible pair is \(.000124962\pm4.54\cdot10^{-10}\), so this lower bound on the debit leaves a discrepancy of about .00002867. The full joint-marginal debit and the optimized pair exponent with this gate are undetermined. The directed test accepts a required debit .000095 and rejects .00010 for this bound. [Trial function](monitor-512.txt) · [Directed calculation](certify.py) · [Output](certify.log)

[수치만] The field-conditioned mean is about +.0303 in the bottom interval \(U\in[-2.04,-1.395]\) and -.00880 in \(U\in[-.75,-.105]\). On the smoother optimized branch the analogous angular test costs about .00009094 against the premonitor excess .00026172. Its conditional second Hermite has squared mean averaged over fields about \(4.94\cdot10^{-6}\); its contribution \(E[(E[Z^2-1\mid H])^2]/4\) is about .00000124 as a quadratic diagnostic. These Hermite coefficients are diagnostics and do not bound the full entropy above or below by themselves. [Quadrature and diagnostics](screen.py) · [Output](screen.log)

    python -B screen.py
    python -B certify.py

## Alternative scalar gates on the same exact field law

[수치만] At \(a=-.12,\tau=.99\), 67- and 96-node full-marginal stationary systems give excess .000068822402 at \(q=.69\) although the .97 branch is negative. At \(\tau=.98\), the excess at \(q=.72\) is .000188964493. These are stationary branches with the entire one-spin law prescribed. Each scan omits two unreturned stationary points near the endpoint, which has its separate conditional test. The two implementations establishing actual obstructions below use feasible continuous laws. [Parameter scan](parameter_scout.py) · [67 nodes](parameters-67.log) · [96 nodes](parameters-96.log)

[증명 / 구간산술 인증] On 256 exact field bins the positive-completion construction of the [original witness](../e758-middle/PROOF.md) gives the following strict inequalities. The debit applies with this entire row law and the indicated diagonals and lengths fixed, before optimization over any alternative channels or row couplings.

| \(a\) | \(\tau\) | \(q\) | Single rate | Feasible raw excess | Angular debit lower | Resulting score upper for this trial |
|---:|---:|---:|---:|---:|---:|---:|
| -.12 | .99 | .69 | .00170276938 | .00003708320 ± .000000000007 | .000494198317 | -.0004571150 |
| -.12 | .98 | .72 | .00162658365 | .00015152607 ± .000000000004 | .000515076005 | -.0003635499 |

[증명] In each row the one-spin rate includes the squared-length cost \((\tau-1-\log\tau)/2\) and the diagonal cost \(a^2/4\). For the .69 test use \(\ell_-=-.05254,V_-=1\); for .72 use \(\ell_-=-.04265,V_-=.99736\). The positive parity parameters enforce both sums. The two frame monitors are each piecewise constant on the 256 field bins. Their test targets vanish on the given one-spin law. The debit exceeds the actual unmonitored score, so neither of these particular field/channel witnesses has nonnegative pair excess when the indicated empirical frame monitor is imposed. Global optimality over all pair laws is open. [Single rates](../e758-middle/parameter-map.log) · [Raw .69](nearby-69.log) · [Raw .72](nearby-72.log) · [Debit .69](debit-69.log) · [Debit .72](debit-72.log)

    python -B nearby.py
    python -B nearby_monitor.py
    python -B nearby_check.py .69
    python -B nearby_check.py .72
    python -B nearby_debit.py .69
    python -B nearby_debit.py .72

[수치만] On the original translated .7578 law, a 42-point parameter scan at \(\tau=2-v/(2-m)-a-.00010\) samples just inside the central curvature threshold. The smallest sampled maximal finite-overlap excess is about .000020714, near \(a=-.122,\ \tau=.9964826,\ q=.68\). These stationary tests motivated changing the one-site density. Varying the support lower endpoint, variance, higher polynomial coefficients and scalar gates together produces the [certified alternative at .758](shape-proof/PROOF.md). One exploratory continuation of that parameterization to .759 did not find a feasible positive-rate candidate. It supplies no mathematical obstruction at .759. [Original curvature-edge survey](curvature-edge.log) · [Shape optimization](shape_safe.py) · [Continuation attempt](continuation-.759.log)
