# Independent spherical certificates

**[Proof and interval certification]** The representative continuum inequality and the threshold comparisons through degree 99 both hold. The calculation uses the standard Python library, integer arithmetic and the manuscript formulas. The interpreter flags in the replay keep bytecode out of the source tree.

| Test | Archived Arb process, seconds | Independent process, seconds | Agreement |
|---|---:|---:|---|
| 1-FRSB residual on the closed normalized parameter interval | 0.211 | 0.049 | Same bound and intersecting contact enclosures |
| Degree criterion, \(4\le p\le99\) | 0.460 | 1.328 | All 96 critical-c enclosures intersect, both procedures prove the full-interval comparisons |

These are observed wall times including interpreter startup on the same host; they vary with load. The historical degree source wrote its output in an isolated temporary directory and reproduced the archived table byte for byte. Its code is optional for benchmarking. The independent check reads the archived output only after running both of its mathematical suites.

## Arithmetic

Every endpoint is represented as \(m/2^{208}\) for an integer \(m\). Interval addition is exact, products use minima and maxima of the endpoint products with integer floor and ceiling, and division uses a directed reciprocal after checking that the divisor excludes zero. The integer square root gives the square-root endpoints. For a scalar logarithm write \(x=2^e z\) with \(1\le z\le2\), and let \(t=(z-1)/(z+1)\). Sum the terms \(2t^{2j+1}/(2j+1)\) for \(0\le j<72\), bounding the discarded positive tail by \(2t^{145}/(145(1-t^2))\). The same series at \(z=2\) encloses \(\log 2\). Every operation, including the evaluation of the tails and the signs used to enclose the roots, is outward. The functions used by the independent check are in [intervals.py](intervals.py).

## Residual sign for the ground-state optimizer

Let \(q\) be the representative contact, \(h=(\xi''(q))^{-1/2}\), \(d=(1-q)/[(\xi'(1)-\xi'(q))h]\), \(l=(h-d)/(1-q)\), with \(\xi(t)=0.7t^2+0.3t^6\). Signed bisection encloses a root of
\[
l^2[\xi(1)-\xi(q)-(1-q)\xi'(q)]-\log(h/d)-d/h+1=0.
\]
The brackets and inequalities \(d>0\), \(9q^4<7/5\), \(l>18q^3/\xi''(q)^{3/2}\) are checked directly. Let \(s=1-q\), \(y=(x-q)/s\), \(\phi=h+(d-h)y\), and
\[
H(x)=g(x)+k(x-q)^3(1-x)^2 .
\]
By the two contact equations and the definition of \(h\), \(H,H',H''\) vanish at \(q\) and \(H,H'\) vanish at \(1\). Both identities are exact for the root retained by bisection. On the closed right-hand branch the sextic
\[
R(y)=\phi^2 H''(x)
=\big[7/5+9(q+sy)^4+ks^3(6y-24y^2+20y^3)\big]
  [h+(d-h)y]^2-1
\]
has constant coefficient zero identically. For \(k=2/5\), the six nonconstant Bernstein coefficients have signs \(-,-,-,+,+,-\), verified by integer intervals. In particular \(H'''(q)<0\) since the derivative of \(R\) there has the sign of the Bernstein coefficient of index one. To exhibit a checkable cover, the verifier uses de Casteljau subdivision at \(y=1/2\) and checks that the shared endpoint is nonzero. On each half, the Bernstein list has one change of sign after zeros are removed. For a polynomial of Bernstein degree \(n\), substituting \(z=y/(1-y)\) and multiplying by \((1+z)^n\) converts each Bernstein coefficient of index \(i\) to the power coefficient multiplied by \({n\choose i}>0\). Descartes' rule bounds the number of roots in the open interval including multiplicity. Apply the same change in affine coordinates on both halves. There are at most two roots in \(q<x<1\).

If \(H(x_0)=0\) for any \(q<x_0<1\), Rolle between its three zeros supplies two interior zeros of \(H'\), in addition to \(H'(q)=H'(1)=0\). These four zeros in turn require at least three distinct interior zeros of \(H''\). Positivity of \(\phi\) contradicts the bound for \(R\). As \(H'''(q)<0\), \(H<0\) throughout that open interval. This implies the non-strict bound stated in the manuscript and the same continuum variational certificate.

**Changed-input controls.** At \(k=13/20\) the same verifier fails its left sign. A directed evaluation at \(y=1/8\) gives \(0.00000201197214677376<H<0.00000201197214677377\). To evaluate \(g(x)\) directly, with \(A=1-x,\ z=lA/d\), use
\[
g(x)=A\xi'(1)-\xi(1)+\xi(x)-[z-\log(1+z)]/l^2 .
\]
Dropping the right half leaves a nonempty incomplete interval family. The shared cover checker rejects it. [Checker](ground.py)

## Ground depth versus spectral threshold for degrees through 99

The root enclosure uses \(4p(1+u)^2 T_p(u)\); positivity of its multiplier preserves the signs. Differentiating directly, \(4p(1+u)^3 T'_p(u)=2u^2(p-3-u)\). The verifier checks equality of the integer coefficient lists for every degree, including \(p=3\). This gives \(T_3<0\) on the positive half-line, and uniqueness of the bracketed positive root \(W=W_p\) for \(4\le p\le99\).

For the interior region set \(k=p-2\), \(x=\sqrt{1+(p-1)u}\), \(J=\int_0^1(1+(p-1)u t^k)^{-1/2}\,dt\), \(j_0=(2+u)/(2(1+u))\), and \(L=\int_0^1\sqrt{1+(p-1)u t^k}\,dt\). Integration by parts gives \(pL=2x+kJ\) and \(J+kuJ'=1/x\). After subtracting the corresponding expression for \(j_0\), the source is
\[
1/x-j_0-kuj'_0=(x-1)^2(k-x)(x^2+kx+2k)/(2x(x^2+k)^2).
\]
It is positive for \(1<x<k\). Coefficient equality is checked after multiplying by the denominator and positivity follows in \(x=1+(k-1)t\): after extracting \(t^2(1-t)\) all coefficients in the remaining numerator are positive. Since \(J(0)=j_0(0)\), multiply the ODE by \(u^{1/k-1}/k\) and integrate. This gives \(J>j_0\) even at \(x=k\), hence \(L>f_m\) for \(0<u\le p-3\). The verifier separately checks the polynomial identity
\[
 f_m-f_i=\frac{2x(k-x)(x-1)^2}{p(k+px^2)}\ge0.
\]
Thus the unrestricted and maximum-specific inner comparisons are both covered.

In the exterior region the independent program verifies, on the whole interval \([p-3,W]\),
\[
 \max\{Q_p(u,W),\, L(u)-f_o(u)\}>0,\qquad
 p Q_p=\sqrt u-\frac{(p-1)\sqrt W}{1+W}
       +\frac{(p-2)(\sqrt u+\sqrt W)}{2(1+u)(1+W)}.
\]
A sign-preserving bisection followed by directed evaluation gives \(W\). The cover extends through the outer endpoint of its root enclosure. On a box \([a,b]\) use the displayed interval expression for \(Q_p\) or a lower bound on \(L(a)-f_o(b)\); both \(L\) and \(f_o=1+u/p+(p-2)u/[2p(1+u)]\) are increasing. The integrand \(f(t)=\sqrt{1+C t^k}\) with \(C=(p-1)a\) is convex on \([0,1]\), since
\[
 f''(t)=\frac{Ck t^{k-2}[(k-1)+C(k/2-1)t^k]}{2(1+Ct^k)^{3/2}}\ge0 .
\]
The composite midpoint rule on 64 rational panels gives a lower bound. This computation uses neither the historical chord rule in \(t^k\) nor its Taylor subdomain. The 96 degree covers used 196 support-function boxes and eight midpoint boxes. Adjacency, both endpoints and the complete degree list are checked.

**Changed-input controls.** Raising the exterior threshold from zero to \(0.20\) fails at \(p=4,u=1\), with \(Q_p<-0.0060867470742\). A composite trapezoid upper bound from the same convexity gives \(L-f_o<0.0052035157985\). Removing the second half of the exterior \(p=4\) domain leaves certified pieces in its first half and fails the coverage check. [Checker](degree.py) · [Degree table](degree-results.csv)

## Reproduction

From this directory run the independent computation with `python3 -B audit.py`. It needs only standard-library Python. [Timings and controls](results.json) · [Archived reference values](prior-phase.csv) · [Reference residual result](prior-ground.txt).

To repeat the separate baseline timing, run `python3 -B baseline_timing.py /path/to/python-with-flint /path/to/spherical-complexity-v2`. This optional command executes copies of the earlier programs in subprocesses under temporary directories here. Its output data are consumed only by the final comparison. [Timing inputs](prior-timing.json)
