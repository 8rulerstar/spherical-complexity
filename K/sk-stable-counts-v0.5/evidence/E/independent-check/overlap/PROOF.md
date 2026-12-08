# Central expansion and the exterior of the positive-slack contact

[증명] Let \(J_\epsilon(e)\) be the one-state rate with \(m=2e\), \(v=2-2e-\epsilon\). Write \(\Delta_\epsilon=R_\epsilon-2J_\epsilon\), and fix the same cap for both replicas. We split at \(q_0=.1\). At zero slack the optimized pressure is even and has zero quadratic coefficient. At positive slack its quadratic coefficient is \(-\epsilon v(4e+\epsilon)/(2(2e+\epsilon))\). The following expansion evaluates the optimized quartic coefficient itself. The full-interval sign also uses a Taylor remainder. [Pair variational law](../../map/METHODS.md) · [Strict-slack derivation](../../correction/uniform/PROOF.md)

## Quartic coefficient of the optimized pressure

[증명] Let \(F(q,x)\) be the unprofiled two-block objective including the two linear moment corrections, with \(x=(z_+,z_-,l,g)\), \(x_0=(e,e,l_s,g_s)\). Near zero the stationary path has tangent \(x_1=(a,-a,0,0)\), \(a=ev/(2-v)\). This follows by differentiating the two mean-shift equations and using exchange of the blocks. Put \(y(q)=x_0+q x_1,\ H=F_{xx}(0,x_0)\), \(B=[q^2]F_x(q,y(q))\), and \(C=[q^4]F(q,y(q))\), where brackets select Taylor coefficients including the factorial divisor. The stationary correction of order two is \(-H^{-1}B\). Expansion of \(F\) about \(y(q)\) gives the exact coefficient
\[
 \alpha_4=C-\tfrac12B^{\mathsf T}H^{-1}B.
\]
To compute \(H\), let \(c=\mathrm{Cov}(h,h^2)\), \(d=\mathrm{Var}(h^2)\) under the one-field law. Independence at zero gives
\[
 H=\begin{pmatrix}v-2&0&v&c\\0&v-2&v&c\\v&v&2v&2c\\c&c&2c&2d\end{pmatrix}.
\]
The shift block is strictly negative definite. The tilt covariance block is strictly positive definite because \(h,h^2\) have no affine dependence on an interval of positive density. The Schur complement is positive definite. The stationary point therefore varies analytically for interior multipliers. At \(e_c\) the zero-overlap quadratic multiplier is zero. The calculated quadratic coefficient of \(g(q)\) is strictly negative there, so the analytic saddle is admissible for small nonzero \(q\) also at that endpoint. For \(\mu_k=E h^k\), integration by parts gives \(\mu_k=((e+l_s)\mu_{k-1}+(k-1)\mu_{k-2})/(1-2g_s)\) for \(k\ge2\).

[구간산술 인증] At zero slack the quartic coefficient is below \(-.0001\) throughout the critical shape range \(1.08816\le t\le1.87\) on its physical branch. Two quadrant integrals, independently partitioned over \(t\), give \(\alpha_4(.70)=-.18221857920036\ldots\) and \(\alpha_4(.74)=-.04619865271332\ldots\). Requiring \(\alpha_4(.74)\le-.1\) fails in both implementations. To extend the strict sign from a neighborhood of zero to all \(0<|q|\le.1\), the calibrated even upper trial has \((U-2J)/q^4<-.0000165\) there, including the higher-order remainder. This avoids subtraction of two nearly equal pair pressures on a mesh. [Coefficient and checks](quartic.log) · [Alternate integral](quartic-replay.log) · [Full remainder](../../map/center/PROOF.md)

## Exterior comparison at variance slack .01

[구간산술 인증] Cover \(e\in[.6721329758,.74517518]\), slightly extending below \(e_c\) to include it. For \(0<|q|\le.1\) the analytic quadratic coefficient and the outward remainder control give a uniform strict excess upper of \(-.0000121q^2\) on this range. The 816 shape boxes also verify \(J_{.01}''(e)<0\). The independent correlation-integral replay used 1,249 subboxes. For \(.1\le |q|\le .998\), the middle trial uses a value plus a derivative enclosure in \(q\). A fixed trial depends on energy via \(-4le-2g(4e^2+2-2e-.01)-2J_{.01}(e)\), a convex function, so the two energy endpoints suffice. We removed one contact rectangle \([.74517515,.74517518]\times[.786,.791]\). The complement is tiled by 4,395 rectangles, checked by rational intervals on all 29 energy strips, by a separate rational sweep on 423 overlap strips, and by two Gaussian integral formulas. Deleting a middle rectangle makes the overlap-direction sweep reject a gap in the energy slice. The verified upper on the primary boxes is less than \(-2.58\cdot10^{-10}\). For \(|q|\ge.998\), \(J_{.01}-H(.001)>.01091\), by concavity and the two energy endpoints. Counting partners in a Hamming ball gives \(\Delta_{.01}\le H(.001)-J_{.01}\). Negative overlaps exchange the two blocks. [Central remainder](center.log) · [Middle cover](middle.log) · [Independent cover](exterior-replay.log)

[증명] In the removed rectangle the maximized nonzero-overlap branch is strictly increasing in energy and strictly concave in positive overlap. Its unique crossing and maximizing overlap are enclosed in the [contact calculation](../contact/PROOF.md). For \(e_c\le e<e_B(.01)\) the unique maximum is zero. At the crossing it ties exactly with \(\pm q_B(.01)\). Immediately above the crossing the local maximum is positive, and a fixed overlap has positive excess continuously from .74517518 through .75. Positive variance slack yields strictly negative quadratic curvature, so the usual local second-moment and concentration argument applies before the crossing at any fixed energy. These claims concern the chosen hard cap. A direct control at \(e=.74531,q=.79\) rejects extending the global negative comparison to that energy. [Control](../contact/gate-points.csv)

[구간산술 인증] From E with NumPy, SciPy and python-flint, using assertions:

    python3 -B independent-check/overlap/exterior.py center
    python3 -B independent-check/overlap/exterior.py middle
    python3 -B independent-check/overlap/exterior.py replay
    python3 -B independent-check/overlap/quartic.py
    python3 -B independent-check/overlap/quartic.py --replay
