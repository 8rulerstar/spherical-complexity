# Positive slack up to the cap contact

[증명] Use the local energy windows and hollow Gaussian SK normalization of the [base comparison](../../map/METHODS.md). Set \(m=2e,\ v_0=2-m,\ v=v_0-\varepsilon\). Write \(J_\varepsilon\) for the one-state rate and \(\Delta_\varepsilon(q)=R_\varepsilon(q)-2J_\varepsilon\). For every fixed \(.70\le e<e_B\), the following explicit choice is sufficient for all overlaps:
\[
  0<\varepsilon\le \min\{10^{-9},(e_B-e)/2\}.
\]
Then zero is the unique pair maximum and \(0<J_0-J_\varepsilon<.348\varepsilon\). For an entirely rational rule below .74564467728126, replace \(e_B\) on the right by this certified lower endpoint. Larger admissible slacks on particular intervals are in the [direct covers](../cover/). The condition above is sufficient.

[증명] At fixed mean the moment-matched density on the half-line has natural quadratic coefficient \(-\beta^2/2\). Relative to the one-state Gaussian row law its quadratic tilt is \(g=(1-\beta^2)/2\). The envelope identity is \(\partial_vJ=-g\). Thus
\[
 L_\varepsilon=J_0-J_\varepsilon=\int_0^\varepsilon [-g(e,\,v_0-u)]\,du.
\]
The pair curvature at zero is
\[
 K_\varepsilon=\partial_{qq}\Delta_\varepsilon(0)
 =\frac{v[m^2-(2-v)^2]}{2-v}
 =-\varepsilon v\,\frac{4e+\varepsilon}{2e+\varepsilon}.
\]
The shifts have the calibrated slopes \(\pm ev/(2-v)\). At zero their derivatives in the optimized pressure give this curvature and the linear and quadratic potential terms match their target moments. Block exchange kills all odd powers. Thus \(K_\varepsilon/2\) is the \(q^2\) coefficient. At the exact cap this coefficient vanishes identically. [Derivatives and projected Hessian cross-check](../loss/METHODS.md)

[구간산술 인증] For \(0\le\varepsilon\le10^{-6}\) use \(r=\phi(t)/\Phi(t),u=t+r,V=1-ru\) and the positive quadratic root \(m=2(2-\varepsilon)/(1+\sqrt{1+4(2-\varepsilon)V/u^2})\). The rectangle \(1.39\le t\le1.87\) covers \(.70\le e\le.74564469\) for each permitted \(\varepsilon\) by the scalar endpoint checks and continuity. The shape is unique at prescribed \(m,v\). Two calibrated Taylor trials enclose the small-overlap pressure uniformly. Both use shifts \(z_\pm=e\pm evq/(2-v)+(e-1)q^2\), linear coefficient \(l+[.54-.8(e-.70)]q^2\) and quadratic coefficient \(g+(e-1)q^2\). The normalization and shift supremum bound are derived in the [central comparison](../../map/center/PROOF.md). After removing \(K_\varepsilon q^2/2\), the remainder is below \(-10^{-5}q^4\) throughout \(0<|q|\le.1\). The same boxes give \(0<-g<.348\) and \(J_\varepsilon>2H(.001)\). The two interval computations use Owen's integral/order 10 and the correlation integral/order 12. A shifted second-derivative requirement at positive slack is rejected by evaluating the actual derivative. [Primary](center.log) · [Replay](center-replay.log)

[증명] For each overlap the strictly smaller variance gate implies \(R_\varepsilon(q)\le R_0(q)\), hence
\[
 \Delta_\varepsilon(q)\le\Delta_0(q)+2L_\varepsilon .
\]
This comparison of normalized rates retains the change in the denominator of the second-moment ratio. On the middle boxes outside the contact rectangle the base cap upper is below \(-1.1\cdot10^{-9}\) in both directed replays, which absorbs \(2L_\varepsilon<.696\cdot10^{-9}\). In the contact rectangle the derivative with respect to energy exceeds .70760. Integrating up to the tie at \(e_B\) gives \(\Delta_0(e,q)\le-.70760(e_B-e)\) for every overlap in that rectangle. The slack rule again leaves a strict negative upper bound. For \(.998\le |q|\le1\) the Hamming partner count gives \(\Delta_\varepsilon\le H(.001)-J_\varepsilon<0\). [Middle and contact replay](middle.log)

[증명] Fix \(e,\varepsilon\) before taking \(n\to\infty\). The negative quadratic term controls the overlap sum in the central region, with its \(O(n^{-1/2})\) binomial prefactor. Compact noncentral overlaps have strict slack, and the Hamming tail is separated from zero. Retune to a slightly smaller variance and a small positive field margin, then take a sufficiently narrow fixed window for each replica's mean and variance. The square-moment ratio of the canonical weighted count is bounded. Positive probability from Paley-Zygmund and the margin/energy/variance order statistic yield a high-probability lower. Removing these auxiliary slacks gives \(J_\varepsilon\) for the inner cap, with the matching upper supplied by its one-state rate. For the outer cap take \(\varepsilon\downarrow0\) at fixed energy after the local count estimate. The constants may depend on \(e,\varepsilon\); a fixed positive slack up to \(e_B\) does not enter this argument. [Finite-size and concentration proof](../../lower/continuation.md)

[구간산술 인증] At \(e=.70,\ q=.8\), parametric contraction around the four-variable interior saddle gives \(-.04013789950<\Delta_0<-.04013789948\); two quadrant-integral implementations certify the enclosure. A stronger upper threshold of \(-.04014\) fails. At the nonzero contact let \(g_p\) denote the pair quadratic multiplier and \(g_s\) the one-state multiplier. The local envelope theorem gives \(\partial_\varepsilon\Delta=2(g_p-g_s)\). The contact equations \(\Delta=\partial_q\Delta=0\) have an invertible Jacobian in \(e,q\) by the signs of \(\partial_e\Delta,\partial_{qq}\Delta\). The local finite-overlap contact branch has \(de_{\rm contact}/d\varepsilon=-\partial_\varepsilon\Delta/\partial_e\Delta\) in \((-.0232489960,-.0232489956)\) at zero slack. This derivative is local. A direct witness at finite slack is in the [controls](../cover/controls.csv). [Stationary point checks](spot.log)

[구간산술 인증] From E, with Python, NumPy, SciPy and python-flint:

    python3 -B correction/uniform/center.py
    python3 -B correction/uniform/center.py --replay
    python3 -B correction/uniform/middle.py
    python3 -B correction/uniform/spot.py
