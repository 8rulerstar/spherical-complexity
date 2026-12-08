# Spherical marked-pair certificate

**[Certified interval arithmetic]** The full closed overlap intervals in the representative \(2+6\) model pass the same pair bounds as the v2 manuscript. This check uses Python's unbounded integers, rational polynomial identities and directed fixed-point intervals of mesh \(2^{-120}\). All verification code is local to this directory or in the Python standard library.

Run from this directory:

~~~sh
python3 -B certify.py
~~~

The script writes the [leaf ledger](pair-ledger.json). Each row stores its exact dyadic endpoints and an integer upper bound for the signed residual, in units of \(2^{-120}\). Every accepted row must have a strictly negative upper bound. Every output here concerns \(p=6,c=7/10\).

| Test | Reference v2 overlap subdivisions | Independent closed cells | Result |
|---|---|---|---|
| \(\Delta/q^4\) at \(E_t,1.60,1.63,1.66\) | 264, 214, 252, 453, plus four center estimates | 8, 8, 9, 17 | agree |
| \(\Delta/q^4<-.002\) on the energy rectangle | 11,472 across 32 energy slabs plus centers | 9 and 19 at its two ends, with analytic convex interpolation | agree |
| Maxima branch, curvature and upper mark | 9 and 378 plus center | 8 and 13 | agree |
| Lower mark and its endpoint slope | 262 cells and 8 derivative cells | 8+16 for the full inequality, 8 for the slope | agree |
| Three simple radial marks | 107, 156, 321 | 36, 55, 109 | agree |
| Two fixed-energy maximizing marks | 120, 211 | 39, 74 | agree |
| Zero marks, \(\Delta/q^2<-.29\) | scalar lower estimate | 8 | agree |

In total there are 17 interval tests and 444 cells. Each test also runs the same evaluator on a stricter, false coefficient, obtaining a rational interior point with strictly positive residual lower bound. Removing an accepted interior cell from each resulting cover makes the same partition check fail. A different control changes the mixed covariance polynomial coefficient from 60 to 59 and fails the coefficientwise identity. The [independent run](result.txt) gives per-test times and witnesses. Tests including their threshold and deletion controls took approximately 0.06 s on the test host, excluding interpreter startup. The six original drivers took [1.6255 s](baseline-timing.txt) in separate subprocesses on the same host, including startup and the original drivers' own additional numerical tasks. The original timings are contextual and do not isolate interval arithmetic.

## Formula derived from the marked covariance

Write \(x=q^2\), \(y=ga\), \(z=E-y\). Inverting the symmetric two-by-two conditional value covariance by its adjugate gives
\[
\frac{\Delta(\sqrt x)}{x}=\frac{N(x)}{D(x)}-\frac{\log V(x)}{2x},
\qquad D=23+18x+63x^2+77x^3+18x^4+9x^5,
\]
\[
N(x)=\frac{90}{7}y^2(1+x+6x^2+x^3+x^4)-120yzx^2
    +\frac{10}{3}z^2x^2(23+18x+9x^2),\qquad
V(x)=1+\frac{207x+207x^2+81x^3+81x^4}{256}.
\]
These rational polynomial identities are checked by cross multiplication against the entries evaluated directly from \(\xi,\xi',\xi''\) in [identities.py](identities.py). The polynomial \(D\) has positive coefficients. Define \(L=(V-1)/x,\ W=V+1,\ Z=L/W\). Then
\[
\frac{\log V}{2x}=Z\sum_{k\ge0}\frac{(xZ)^{2k}}{2k+1}.
\]
The implementation bounds the tail of a series starting at degree \(2n\) above by its geometric majorant, \((xZ)^{2n}/[(2n+1)(1-(xZ)^2)]\). At a quartic contact \(a=23/16\), \(NW-LD\) has exactly zero constant term, by an identity in rational numbers. Its quotient by \(x\) is evaluated by removing that coefficient algebraically. With this cancellation,
\[
\frac{\Delta}{q^4}=\frac{(NW-LD)/x}{DW}
-xZ^3\sum_{k\ge0}\frac{(xZ)^{2k}}{2k+3}.
\]
The expression encloses the limit at zero. It also has no singular denominator at \(x=1\). The endpoint \(q=1\) here denotes a limit of the off-diagonal rate. Identical/antipodal configurations are separate terms in a count.

At the lower maximal mark \(a_-\), the root of the one-point rate is obtained by completing the square in energy at radial derivative \(2\sqrt{B}\). Its exact defining equation implies \(\Delta(1)=0\). For \(x\ge1/2\) the rational part of \((\Delta(x)-\Delta(1))/(1-x)\) has numerator \([xN(x)D(1)-N(1)D(x)]/(1-x)\). Partial sums of its numerator coefficients give its polynomial quotient exactly. The log part equals \(\log(V(1)/V(x))/(2(1-x))\), handled by the same convergent series with ratio \([V(1)-V(x)]/[V(1)+V(x)]\), after algebraic cancellation. This tests the endpoint directly, without propagating a fitted slope. An additional interval test certifies the original \(R'(x)>.10\) on \([63/64,1]\), where \(R=\Delta/x\).

At fixed \(x>0,a=23/16\), \(\Delta/q^4\) is convex in the energy: its quadratic coefficient has the sign of \(x^2(23+18x+9x^2)\), positive on this range. Continuity covers \(x=0\). Consequently the endpoint tests certify every energy in the rectangle including its interior. The program separately shows that the decreasing one-point rate has opposite signs at \(1.66853,1.66854\) and that the target interval starts above \(1.64192\).

The \(\pm q\) symmetry used in this certificate follows from the even mixture. It is not imposed on a mixture containing an odd power. [Fixed-point arithmetic](fixed.py) · [Full verifier](certify.py)
