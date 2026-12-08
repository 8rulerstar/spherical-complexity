# Extreme overlaps and the range of a dual search

[증명] Define \(\Delta_\varepsilon(e,q)=R_\varepsilon(e,q)-2J_\varepsilon(e)\) with mean \(2e\) and variance cap \(2-2e-\varepsilon\) in each replica. In the existing pair data the column named \(\mathrm{gamma}\) is the quadratic coefficient \(g\leq0\) multiplying \(X^2+Y^2\). The two-shift hard-cap saddle in these variables profiles the shifts on the real line and both tilt variables on their physical domains. The independent calculation described in the user's message did not specify the normalization of its \(\gamma\). We separately test the quadratic multiplier and a linear multiplier conjugate to the cross sum. [Row and output definitions](../../pair/pair.py) · [Variational problem](../../map/METHODS.md)

[구간산술 인증] At \(e=.75\) the actual pair excesses are enclosed by the intervals below. Reflection exchanges the two blocks at negative \(q\). We computed both signs of .98 directly. The earlier .00398703 is a downward-rounded endpoint of a feasible-trial lower bound; the narrower saddle enclosure is consistent with the independently quoted .003987673 rounded to nine decimal places. [Prior bracket](../../pair/METHODS.md) · [Two interval evaluations](saddles.csv)

| \(q\) | \(\varepsilon\) | \(\Delta_\varepsilon(.75,q)\) | Quadratic coefficient \(g\), rounded |
|---:|---:|---:|---:|
| .83 | 0 | (.0039876727498, .0039876727502) | −.31726369 |
| .83 | .01 | (.0050731283104, .0050731283108) | −.33727668 |
| ±.98 | 0 | (−.0075300647165, −.0075300647161) | −.19525158 |
| ±.98 | .01 | (−.0039384844209, −.0039384844205) | −.20861922 |

[구간산술 인증] Each sign of the overlap was evaluated with two independent bivariate-normal probability integrals (Owen and the sine-correlation representation). At each proposed saddle an interval Newton contraction encloses a stationary point on the physical interior \(g<0\). Strong concavity in shifts and convexity in the two external multipliers give the global value. The a posteriori argument applies over the full parameter domains. Direct finite bounds \(g\in[-6,0],[-24,0]\) agree numerically with the unboxed result at all tabulated rows; the actual multipliers are in \((-.4,0)\). Clipping to \([-.10,0]\) at \((e,q,\varepsilon)=(.75,.98,.01)\) leaves a residual above .026 in the **interior** stationarity equations, and the certified optimizer is outside this interval. Thus the quadratic multiplier in this code does not exhibit clipping at radius six. [Checker](saddles.py) · [Output](saddles.log)

## A linear multiplier for the shared block sum

[증명] Fix the certified common block shifts and the two symmetric external tilts for \(e=.75,\ |q|=.98,\ \varepsilon=.01\). For block correlation \(r=\pm q\), write \(w=(1+r)/2,\ C=(X-Y)/2,\ I=(X+Y)/2\). Before conditioning on \(I\ge|C|\), the tilted \(I,C\) are independent normals with
\[
 v_I=\frac{1+r}{2(1-2g(1+r))},\quad
 v_C=\frac{1-r}{2(1-2g(1-r))},\quad
 m_I=\frac{z+(1+r)l}{1-2g(1+r)},\quad m_C=0.
\]
Thus the retained \(C\)-density is proportional to
\(\exp[-c^2/(2v_C)]\Phi((m_I-|c|)/\sqrt{v_I})\).
If \(n\ell\) is a target cross sum, its blockwise mean is \(t=\ell/w\). In these units let \(K(\eta)=\log E[\exp(\eta C)]\); the rate per row is \(\sup_{\eta\in\mathbb R}[\eta t-K(\eta)]\). Its derivative satisfies \(K''(\eta)=\operatorname{Var}_\eta(C)>0\). The range search doubles its radius until \(K'(-B)<t<K'(B)\), then bisects or solves the strictly monotone moment equation. For \(\ell=0\), symmetry gives \(\eta^*=0\) exactly. The nonzero \(\ell\) trials in this diagnostic evaluate only a conditional block rate at the fixed symmetric external tilts. Equal exact replica energy fixes \(\ell=0\) in the hard pair objective with both means prescribed. [Gaussian block normalization](../../pair/METHODS.md)

[구간산술 인증] The minority block \(r=-.98\) has \(w=.01\), for either sign of \(q\). Its tilted mean at \(\eta=6\) is in \((.07794477018,.07794477019)\). The table gives rigorous values. The omitted cost is \(I(t)-\sup_{|\eta|\le6}[\eta t-K(\eta)]\), expressed per row of that block. Multiply by .01 for the cost per spin. For \(\ell<0\) symmetry reverses the sign of \(\eta\).

| \(\ell\) | \(t\) | Optimal \(\eta\) | Successful search radius | Omitted cost at radius six |
|---:|---:|---:|---:|---:|
| 0 | 0 | 0 | 6 | 0 |
| .001 | .1 | (7.700704, 7.700709) | 12 | (.018746887620, .018746887623) |
| .003 | .3 | (24.002581, 24.002586) | 48 | (1.951290294474, 1.951290294478) |

[구간산술 인증] Integrate the positive half-line using the even density, the factor \(2\cosh(\eta c)\) for the normalizer, and \(2c\sinh(\eta c)\) for its derivative. The interval implementation integrates directly on ten panels of length .5. For \(R=5,\ c\ge R>m_I,\ \eta\ge0\) the unnormalized sum is bounded by \(2\exp[\eta c-c^2/(2v_C)-(c-m_I)^2/(2v_I)]\). If \(a=R/v_C+(R-m_I)/v_I-\eta>0\), tangent majorization bounds its integrated tail by the endpoint value divided by \(a\); the derivative tail has factor \(R/a+1/a^2\). Opposite signs of \(K'(\eta)-t\) at the proposed endpoints give a root enclosure. At the lower root endpoint the objective value and its tangent bound the true optimum on the enclosed interval. Directly evaluating \(K'(6)\) rejects the artificial clipped solution and quantifies the cost loss. Adaptive floating-point quadrature on the unbounded half-line provides an independent numerical check. [Certified intervals](bridge-certified.csv) · [Computed failed and passed searches](bridge-certified.log) · [Independent radius sweep](bridge-search.csv)

[수치만] Reproduce from this directory with Python 3, SciPy, NumPy and python-flint (0.9.0 in this run). Preserve the relative paths to E/correction/cover and E/map. The zero-slack and positive-slack values of \(J\) are normalized separately in saddles.py.

    python3 -B saddles.py
    python3 -B cramer.py
    python3 -B cramer_verify.py
