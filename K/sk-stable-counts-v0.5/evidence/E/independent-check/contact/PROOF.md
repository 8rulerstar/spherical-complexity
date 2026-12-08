# Finite-overlap contact with variance slack .01

[증명] Set \(m=2e,\ v=2-2e-.01,\ M=m^2+v\). Write \(J(e)\) for the one-replica annealed exponent with this cap and \(R(e,q)\) for the corresponding hard pair exponent, with the same cap applied separately to each replica. Define \(\Delta(e,q)=R(e,q)-2J(e)\). All energies here are after the local-window limit. Within the rectangle
\[
 [.74517515,.74517518]\times[.786,.791]
\]
there is a unique positive overlap maximizing \(\Delta\) at each energy, and the maximized value is strictly increasing. The unique energy where this local maximum is zero and its maximizing overlap satisfy
\[
 .74517516427582<e_*<.74517516427588,\qquad
 .78866946586<q_*<.78866946588 .
\]
The local comparison is separate from the exterior energy-overlap cover. For every \(e_*< e\le.75\) a nonzero overlap has strictly positive excess. [Directed contact calculation](contact.log) · [Second directed calculation](replay.log)

[증명] The two positive-quadrant blocks use covariance \(1,\rho=\pm q\), independent common Gaussian shifts and common linear and quadratic row tilts \(l,g\). Let \(F\) include the discrete overlap entropy, both shift costs and the tilt correction \(-4le-2gM\). Put \(x=(z_+,z_-,l,g)\). Relative to the zero-slack objective \(F\), the correction to the value is \(+.02g\) and to its gradient in \(x\) it is \(+.02\) in the final coordinate. The single-state baseline also uses the inner cap. At a root of \(F_x=0\) with \(g<0\), the tilted joint laws in both blocks attain the two global replica means and saturate their variance caps. The shift objectives are strictly concave. Testing the optimizing shifts at convex combinations of the tilts proves strict convexity in the two tilt coordinates after maximizing over shifts. Thus the verified saddle yields the actual hard pair exponent. The same-center energy-window bridge comparison used for this assertion is given in the [pair calculation](../../pair/METHODS.md) and the [hard-cap saddle proof](../../map/METHODS.md).

[증명] The stationary value satisfies
\[
 \partial_{qq}\Delta=F_{qq}-F_{qx}F_{xx}^{-1}F_{xq},\qquad
 \partial_e\Delta=4(l_s-l)+2(8e-2)(g_s-g),
\]
where \(l_s,g_s\) are the single-state tilts for \(v=2-2e-.01\). The target shape \(t\) solves \(V(t)/(t+\phi(t)/\Phi(t))^2=v/(2e)^2\), a strictly decreasing function of \(t\); the target ratio decreases with \(e\). Endpoint shape enclosures therefore suffice to bound all baseline values and tilt multipliers in each energy box. The strict monotonicity argument normalizes the mean to one and uses the positive definite covariance of the linear and quadratic field statistics, as in the hard-cap proof.

[구간산술 인증] The checker uses a uniform Krawczyk enclosure of the four stationary variables on every parameter rectangle. In the original proof's weighted norm the contraction estimate includes interval products with both \(F_{xq}\) and \(F_{xe}\); strict inequalities also establish invertibility of the Hessian. The 512-cell Owen-integral evaluation and 384-cell sine-transformed correlation evaluation both prove \(\partial_e\Delta>.8820,\ \partial_{qq}\Delta<-.1361\). At the overlap endpoints the actual derivative points inward. Consequently the maximum in this interval is attained at a single interior point. The optimizing value at a fixed energy is between \(\Delta(e,q_0)\) and \(\Delta(e,q_0)+(\partial_q\Delta(e,q_0))^2/.18\), for \(q_0=.78866946587\), using the weaker verified curvature bound \(-.09\). These two-sided profile tests give opposite signs at the two displayed contact-energy bounds. Across this narrow energy bracket the derivatives at both displayed \(q_*\) endpoints point strictly inward. This proves the enclosure without interpreting floating-point root proposals as evidence. [Owen-integral boxes](boxes.csv) · [Correlation-integral boxes](replay-boxes.csv)

[구간산술 인증] Beyond the transition rectangle the same fixed \(q_0\) gives positive excess at \(e=.74517518\) and \(\partial_e\Delta>.8622\) up to .75. The two directed evaluations cover the energy ray with 64 and 62 intervals. A claimed \(q\)-curvature upper bound of \(-.4\) fails at the actual saddle on recalculation. Both implementations share the contraction method and Arb arithmetic. The correlation-integral implementation changes the Gaussian coordinates, the quadrature, the single-state bracket and value calculation, and the initial interval partition. The arrays of printed derivative bounds in the CSVs are informational. All acceptance decisions use interval comparisons directly.

[구간산술 인증] Checking the same fixed overlap in two variance conventions gives the following rounded values. The cap column is the variance subtracted from \(2-2e\). The previously exhibited lower bound \(+.00398703\) at \(e=.75,\ q=.83,\ \varepsilon=0\) is valid. The actual optimized excess here agrees with \(+.003987673\) to the reported precision. [Directed values and computed control](gate-points.log)

| \(e\) | \(q\) | Excess at \(\varepsilon=0\) | Excess at \(\varepsilon=.01\) |
|---:|---:|---:|---:|
| .74492 | .79 | −.000804063788 | −.000229899049 |
| .74531 | .79 | −.000455716741 | +.000121216142 |
| .75000 | .83 | +.003987672750 | +.005073128311 |

[구간산술 인증] Reproduce from this directory using Python, NumPy, SciPy and python-flint. The certified run used python-flint 0.9.0 with assertions enabled.

    python3 -B verify_contact.py
    python3 -B verify_contact.py --replay
    python3 -B gate_points.py
