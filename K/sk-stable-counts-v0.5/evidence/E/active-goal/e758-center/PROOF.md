# Two-bond product curvature at depth 0.758

[증명] [구간산술 인증] For the compact translated sextic row law with squared residual norm \(t=.99\), the two-replica exponent is strictly below twice the one-state exponent for \(0<|q|\le .01\). At \(q=0\) equality holds only at the independent row pair. The interval certificate includes every pair of signed row moments and works for the centered-law translates at every \(e\in[.7578,.758]\). At .758 the optimized local quadratic coefficient lies in \((-.001837439,-.001837438)\). The positive joint one-state exponent at that depth exceeds .00135019534; its two-gate cost includes \((t-1-\log t)/2\). These results concern the central interval of overlaps. [Parameters](../second-tail/example758.json) · [Joint one-state bound](../second-tail/example758.log) · [Uniform center](translated.log)

## A scalar channel and its reflection

[증명] Let the one-state targets be aligned field mean \(m\), variance \(v=r^2\), residual Rayleigh diagonal \(a\), and residual squared norm \(t>0\). Write \(q\) for the overlap, and \(x=E[sU]=E[sV]\), \(y=E[sUV]\) for the signed standardized field means and cross moment with sign weights \((1\pm q)/2\). For one parity channel put
\[
 n=x^2/(1+q),\quad R=1+y-n,\quad D=rx/(1+q),\quad
 d=n(m+D)+2DR,\quad l=(mx+r(1+y))^2/(1+q)+D^2R .
\]
The other channel uses \((-q,-x,-y)\). The log-moment contribution from the displayed channel is
\[
 F(q,x,y)=\lambda d+\eta l-\tfrac12\log(1-2\eta R)
          +{R^2(\lambda+2\eta D)^2\over1-4\eta R}.
\]
Indeed, make orthonormal the two sum/difference spin directions and project onto their two complementary residual directions. The diagonal Gaussian in each residual direction has variance \(2/n_{\rm sites}\), while squared complementary-column length is an independent scaled chi square. Completing the Gaussian squares at the two multipliers gives this expression. The shared off-diagonal scalar is centered and contributes zero log moment per site at these interior parameters. The pair gate upper is the sum of both channels with the offset
\[
 -2\lambda a-2\eta(v+a^2+t)+a^2/2+t-1-\log t.
\]
This is exactly the physical two-gate calculation in a form free of channel square roots. [Conditional second-residual derivation](../second-residual/PROOF.md)

At the product and \(0<t<2\) the fixed multipliers \(\eta=(1-1/t)/2\) and \(\lambda=a(1-4\eta)/2\) are admissible and make the offset plus the two channels zero. Fix them for the whole small-overlap upper. For the local coefficient, optimizing them has no effect through order two. The channel sum is even under common sign reversal of the three signed coordinates, also after differentiating in either multiplier. The mixed derivatives between the multipliers and the three signed coordinates therefore vanish at the product. The log-moment Hessian in the multipliers is positive definite there: the tilted Rayleigh diagonal fluctuates independently at positive scale, and the independent chi-square component provides independent squared-length fluctuations. The smooth stationary minimizer continues for small signed coordinates. Under that symmetric tilt the two physical Rayleigh values and squared lengths have equal means and concentrate. Specifically the physical differences involve the off-diagonal Gaussian (of order \(n_{\rm sites}^{-1/2}\)) and the scalar product of the two independent complementary columns (also of this order). Thus requesting both individual gates is compatible with the local dual rate obtained from their sums.

The optimized row entropy through second order equals \(x^2+y^2/2\). A direct local competitor preserving even the two full one-coordinate laws has conditional sign-block densities
\[
 1+{s-q\over1-q^2}\,[x(U+V)+y UV]
\]
relative to the product of the two standardized row laws. They are nonnegative on sufficiently small fixed signed windows by compact support. The per-sign mass is one, and averaging the two densities recovers exactly the product. Their signed moments are \(x,y\), with equal block means for the two coordinates, as required by the GOE symmetry hyperplane. Expanding their entropy gives \(x^2+y^2/2+O((|q|+|x|+|y|)^3)\). The matching local entropy lower follows by testing \(s[x(U+V)+yUV]\) in the entropy variational inequality. For an upper on the raw count, attainment is unnecessary. [Gaussian frame and raw row comparison](../deep-center/GAUSSIAN.md)

## Exact criterion for general two-bond histories

[증명] Represent the quadratic form in \((q,x,y)\) by the symmetric matrix \(G\), with half the cross coefficients in its off-diagonal entries. Its polynomial is
\[
 -v q^2+mr qx+v qy+(v/2-1)x^2-y^2/2
   +2[h^2]F(hq,hx,hy).
\]
Let \(G_{xy}\) be the principal macrostate block. For a negative definite \(G_{xy}\), optimizing over the two signed moments gives \(\det G/\det G_{xy}\) as the coefficient of \(q^2\). Exact expansion yields
\[
 \det G={t v\over8(2-t)}
      [v-(2-m)(2-a-t)]\,[(2+m)(2+a-t)-v].
\]
One can check this polynomial identity without numerical differentiation. Write \(F_0=(1-4\eta)^{-1}\), \(F_1=(2-4\eta)F_0^2\) and \(F_2=F_0^3\) for the three coefficients at \(R=1\) of \(R^2/(1-4\eta R)\). The second-order term of \(d\) is \(mx^2+2rxy-2rqx\); that of \(l\) is \((m^2+v)x^2+2mrxy+v y^2-2mrqx-2vqy+vq^2\). Expanding the two remaining elementary functions at \(R=1\) supplies the entries used in the exact multivariate rational polynomial check. This check multiplies out the determinant and asserts that the difference after clearing denominators is the zero polynomial. [Symbolic calculation](factor.py) · [Factorization](factor.log)

Thus on the branch \((2+m)(2+a-t)>v\) with negative definite macro block and \(0<t<2\), strict product curvature is equivalent to \(v<(2-m)(2-a-t)\). At the fixed target the macro block has opposite sign to \(\bigl(\begin{smallmatrix}.95669803&.10412058\\.10412058&.49770343\end{smallmatrix}\bigr)\), up to the printed rounding. At \(t=1\) the criterion reduces to the one-Rayleigh result. At \(t=1.015\), changing only the bond in the same full local calculation gives a positive coefficient above .00287. The control is a violation by the local branch itself.

At \(t>2\) the product locus already presents a distinct obstruction. Even when the two field columns and their signed moments have product geometry, \(z=(w_1^\top A w_2)^2\) contributes to both residual norms. Conditional on both physical diagonals at \(a\), their joint norm cost is the infimum over \(0\le z<t\) of \(z/2+t-z-1-\log(t-z)\). For \(t>2\) the minimizer is \(z=t-2\), and the two-gate excess above independent norm cost is \(t/2-1-\log(t/2)>0\). At \(t=2\) the product is a boundary stationary case for this fluctuation and the displayed interior determinant does not apply.

## Directed all-macrostate cover for small overlaps

[증명] For \(h=\max(|q|,|x|,|y|)\) write \((q,x,y)=h(z,X,Y)\), and reduce to nonnegative overlap by spin reversal. When \(0<h\le.08\), cover the five faces \(z=1,\ X=\pm1,\ Y=\pm1\). Use the quadratic form after two completed squares; this keeps its small negative Schur complement visible. The row contribution beyond its quadratic is bounded by the previously integrated sextic row moments and Taylor remainder for the signed entropy test. Under translation all standardized moments are unchanged. In the reference density, shifting \(x\) by .0004 and \(e\) by .0002 requires adding .00014 to its coefficient in \(T=(x-m)/.7\), exactly the coefficient conversion in the .758 JSON. [Moment evaluator](../polynomial-center/central.py)

The gate remainder divided by \(h^4\) is at most twice an upper bound for the fourth Taylor coefficient of \(F(wz,wX,wY)\), evaluated at arbitrary real centers \(w\in[-h,h]\). This follows from Taylor's integral remainder after degree three and reflection, which cancels the odd coefficients. The interval Taylor arithmetic in the program directly encloses that coefficient. The rational row part beyond order two uses
\[
 {z^4\over6Q}+{(-vz^2+mr z X+v z Y)z^2\over Q}
 +{vX^2z^2(3-h^2z^2)\over2Q^2},\qquad Q=1-h^2z^2
\]
as its upper after division by \(h^4\). The entropy/determinant estimate is the convergent binomial series bound \(H_2((1+q)/2)-\log2-\log(1-q^2)/2\le q^4/[6(1-q^2)]\).

For \(\max(|x|,|y|)\ge.08\), dropping the pair norm constraint adds at most \(t-1-\log t\) to the one-Rayleigh **excess**. The eight outer rectangles use the resultant exact Rayleigh upper, two elementary entropy bounds, the admissible residual Gram test, and the precomputed-polynomial entropy planes from the sextic row law. A rectangle is discarded only by a strict enclosure, infeasibility, or the homogeneous condition \(hz>.01\). All split endpoints are rationals common to both children. At the zero macro triple the excess is minus the row relative entropy, so equality forces the independent block laws.

[구간산술 인증] At .758 the inner cover visited 409 nodes and accepted 161 leaves, with 46 leaves outside the overlap domain. The largest accepted upper after division by \(h^2\) was below -.00007772. The 352-node outer cover discarded two infeasible leaves, accepted 112 by elementary entropy and 66 by entropy planes. On the full interval \([.7578,.758]\) the inner count is 417 nodes with 163 accepted and 48 outside; the corresponding worst upper is below -.00004348. The outer counts are unchanged. Node and accepting counts are asserted, as is the positive-curvature comparison on the altered gate. [Verifier](cover.py) · [Fixed endpoint](cover.log) · [Energy interval](translated.log) · [Curvature intervals](curvature.log)

[수치만] A separate Cartesian computation constructs four physical vectors with the prescribed Gram matrix, conditions on the two spin columns, and integrates the three independent Gaussian entries in the residual two-dimensional block, with its rectangular Gaussian remainder. Differentiating this expression at the product gives -.001837438773480424 for the specified gate and +.002870940349481457 for its altered version. The determinant identity is checked independently to 44 decimal places at all three tested values of \(t\). [Cartesian calculation](frame_replay.py) · [Results](frame.log)

~~~sh
python3 -B factor.py
python3 -B curvature.py
python3 -B cover.py
python3 -B cover.py --translated
python3 -B frame_replay.py
~~~
