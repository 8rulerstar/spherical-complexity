# Positive variance slack with effective depth intervals

[증명] Fix a listed positive rational \(\epsilon\), set \(m=2e\), \(v=2-2e-\epsilon\), \(M=m^2+v\), and let \(J_\epsilon(e)\) be the one-state annealed exponent. Let \(\Delta_\epsilon=R_\epsilon-2J_\epsilon\) use this same variance cap on both replicas. On each closed depth interval in [the summary](slabs.csv), \(\Delta_\epsilon(q)<0\) for every \(0<|q|\le1\). The local typical exponent for the zero-margin variance-capped count is \(J_\epsilon(e)\). For the boundary-cap and unrestricted counts this gives the lower bound \(J_\epsilon(e)\). Every depth is fixed before taking the thermodynamic limit, followed by the limit of vanishing energy-window width. The supremum over the punctured overlap range is zero, approached as \(q\to0\). Statements here concern the displayed choices of \(\epsilon\); taking a smaller variance cap changes both sides of the comparison.

## Center and energy curvature

[증명] Write \(s=\phi(t)/\Phi(t),u=t+s,V=1-su\). The positive solution of \(m^2V/u^2+m=2-\epsilon\) determines \(e\), \(\beta=u/m\), \(l=t\beta-e\), \(g=(1-\beta^2)/2\), and
\[
 J_\epsilon=\log(2\Phi(t)/\beta)+(1-ts-v)/2-e^2.
\]
At each covered \(t\) the verifier proves \(g<0\), \(e'(t)>0\), and \(J_\epsilon''(e)<0\). The rational shape endpoints bracket the requested closed energy interval. These facts ensure that the hard variance cap is active and the middle-region convexity argument applies. Uniqueness follows from the invertible mean and variance moment map of the one-site normal tilt. [Single state derivation](../../field/PROOF.md)

[증명] Put \(h=.1,\ a=ev/(2-v),\ z_2=e-1\). On \(|q|\le h\) use the two trial shifts \(e\pm aq+z_2q^2\), the linear multiplier \(l+(.54-.8(e-.70))q^2\) and the quadratic multiplier \(g+z_2q^2\). The strong concavity of the two shift objectives bounds their optima by trial value plus half the squared gradient. The resulting even upper function \(U\) has \(U(0)=0\). Matching the one-state moments cancels the external multiplier derivatives. Matching the shift slopes makes the squared-gradient correction start at degree four. Differentiation, with the Gaussian integration-by-parts identities given in the source, yields
\[
 U''(0)=v\frac{m^2-(2-v)^2}{2-v}
       =-\epsilon v\frac{2-v+m}{2-v}.
\]
Thus the coefficient of \(q^2\) in \(U\) is \(U''(0)/2\). This coefficient vanishes at \(\epsilon=0\). [Block identities and zero-overlap curvature](../../lower/continuation.md)

[구간산술 인증] For each shape interval, write \(c_2=U''(0)/2\) and bound
\[
 U(q)/q^2\le c_2+h^2\max\{0,\ U_{4}+[U_6]_+ h^2+[U_8]_+ h^4+
  h^6\sup_{|x|\le h}[U^{(10)}(x)/10!]_+\}.
\]
Here \(U_i\) is the Taylor coefficient at zero. Eight disjoint positive-overlap panels cover the remainder term; evenness gives the negative half. The verifier tests strict negativity and computes \(J_\epsilon''=2(J_{[2]}e_{[1]}-J_{[1]}e_{[2]})/e_{[1]}^3\), where brackets denote Taylor coefficients in \(t\). The independent implementation uses the rotated Gaussian coordinates, a correlation integral, a different one-state normalization and order twelve.

## Away from zero and the finite-window conclusion

[증명] At each fixed two-block trial with quadratic coefficient \(G<0\), the only energy dependence of the upper excess is \(-4Le-2G(4e^2+2-2e-\epsilon)-2J_\epsilon(e)\). It is convex in \(e\) since \(J_\epsilon''<0\). Checking the two endpoints suffices for every interior energy at this fixed trial. On \(.1\le q\le .998\) we combine this bound with the trial value at an interior overlap and an interval derivative times the midpoint displacement. The primary verifier recursively partitions its initial rectangles; the independent implementation checks the resulting exact rational tiling by a sweep across all energy cuts and uses the alternative row integrals. At \(.998\le|q|\le1\) each configuration has at most \(\exp[nH(.001)+o(n)]\) partners, up to a factor of two. The checked bound \(H(.001)<\min(J_\epsilon(e_{\rm left}),J_\epsilon(e_{\rm right}))\), together with concavity, gives the strict pair comparison across the entire tail. [Two-state comparison](../../map/METHODS.md)

[증명] At any fixed energy in the stated interval the strict central curvature persists under a small positive margin and a slightly reduced inner variance. The intermediate comparison is strict uniformly on compact overlap intervals and persists under these perturbations. In a fixed thin inner gate the canonical weighted count loses at most \(O(\eta q^2)\) in the central pair comparison since the trial multipliers differ from their product values by \(O(q^2)\). The uniform bridge factor is bounded, and summing the binomial prefactor \(O(n^{-1/2})\) times \(\exp(-cnq^2)\) is bounded. The positive probability from the second moment is amplified by the order statistic with margin, energy and centered-field-norm slacks. After \(n\to\infty\) remove the perturbations and use the one-state upper bound. This is pointwise in the chosen depth; a simultaneous event across all depths is unnecessary. [Finite-size argument](../../lower/continuation.md)

## Controls and replay

[구간산술 인증] In [controls.csv](controls.csv) each pair of rows keeps the same energy and overlap and changes only the variance slack. For both rows we enclose an actual interior saddle, using both bivariate Gaussian integrations. With a fixed approximate inverse \(B\) and center \(x_0\) we enclose \(|B\nabla F(x_0)|_i+r\sum_j |(I-B\nabla^2 F)_{ij}|<r\) on the box of radius \(r=2\times10^{-15}\). For fixed excess slack the gradient differs from the boundary gradient only by \(2\epsilon\) in its quadratic-multiplier component. Its Hessian in the four saddle coordinates is unchanged. The root lies inside the allowed \(g<0\) region; shift concavity and the profiled tilt convexity identify the attained hard pair value. Requiring a negative actual excess in the altered row fails. In particular, decreasing the variance further can spoil the comparison. Both codes share Arb and use distinct Gaussian coordinates and formulas.

[증명] [구간산술 인증] At the boundary contact \((e_B,q_B,0)\), the interior saddle and the strong negative overlap curvature make the local equations \(\Delta=0,\partial_q\Delta=0\) nonsingular in \(e,q\). Keeping \(\epsilon\) as a parameter, the implicit function theorem gives a local contact branch. Differentiating its value yields
\[
 e_{\rm contact}'(0)=-\frac{2(g_{\rm pair}-g_{\rm single})}{\partial_e\Delta}
 \ \in\ (-.023248996,-.023248995).
\]
Indeed \(M=m^2+2-2e-\epsilon\) has \(\partial_\epsilon M=-1\). The pair multiplier contributes \(2g_{\rm pair}\), while the derivative of \(2J_\epsilon\) is \(2g_{\rm single}\). Both integral implementations check the numerator, denominator, and strictly negative profiled overlap curvature on the known contact box. This local derivative quantifies the shift for infinitesimal positive slack. Each finite interval in the table is certified separately.

[구간산술 인증] Run in this directory with Python, NumPy, SciPy and python-flint. The verification run used python-flint 0.9.0. Numeric proposals in slab.py are accepted only after directed tests. The argument uses the real ball decisions; floating values of upper bounds in large panel files are for display.

    python -B slab.py center
    python -B slab.py middle
    python -B replay.py center
    python -B replay.py middle
    python -B controls.py
    python -B summary.py
