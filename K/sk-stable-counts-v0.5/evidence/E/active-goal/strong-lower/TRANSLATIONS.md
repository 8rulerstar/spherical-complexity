# Continuation of positive lower rates above .75

[구간산술 인증] Positive lower rates hold on the entire interval \([.75,.7528]\). Five translated moment laws give the bounds in the table. In each row the bound at an intermediate \(e\in[L,R]\) is \(J_R+R^2-e^2\); take the largest among the applicable rows. The .7505 endpoint translates the law of the .75 certificate. The other families use distinct one-body quartic tilts.

| \(L\) | \(R\) | Margin at \(R\) | \(k_0\) | Rigorous lower for \(J_R\) |
|---:|---:|---:|---:|---:|
| .7500 | .7505 | .002 | .025 | .0095419865728 |
| .7500 | .7520 | .013 | .041 | .0050291173018 |
| .7500 | .7522 | .024 | .040 | .0036963711557 |
| .7500 | .7526 | .040 | .039 | .0016857806633 |
| .7500 | .7528 | .050 | .038 | .0003281598587 |

At .751 the second row gives a rate exceeding .0065321173018. The right-hand limits for the chosen families do not identify a transition of the unrestricted count. [Directed rate intervals and cover sizes](segments.csv) · [Independent half-line results](translation-check.csv)

[증명] A translated family fixes \(g_0,k_0,v\). If the base law has mean \(2e_0\), margin \(b_0\), multiplier \(l_0\), shifting \(X\) by \(c=2(e-e_0)\) gives margin \(b_0+c\), mean \(2e\), and linear multiplier \(l_0+c(1/2-2g_0)\) in the Gaussian of mean \(e\). The expectations of \((X-b)^2\) and \(\psi_b(X)=((X-b-2.3)^2-1.82)^2\) stay fixed. Entropy and variance are invariant under translations; hence \(J(e)=J(e_0)+e_0^2-e^2\). Lower bounds may use moment windows defined directly in \((X-b)^j\) or in \((X-b), (X-b)^2,\psi_b(X)\); the linear weight, quadratic weight and quartic undo are still controlled. The use of relative-coordinate windows makes exact translations of all hard constraints hold at each finite \(n\).

[증명] For compact signed overlaps away from zero and the two terminal points, use the finite-size pair shift identity on this translated event. The normalized logarithm of the expected pairs minus \(2J\) is bounded at each interior energy by the chord of its two endpoint values plus \(O(1/n)\), uniformly on the compact. The diagonal model changes only the \(O(1/n)\) correction. In the hollow ensemble each common-field block of size \(k_\pm\) has shift-density quadratic contribution \(-c^2 k_\pm n/[4(k_\pm-1)]\), as in the cited proof. In full GOE the corresponding variance on the all-ones block direction gives \(k_\pm\) in place of \(k_\pm-1\). The two scalar Gaussian changes of measure and Hölder use no special property of the relative-coordinate gates beyond exact translation. At each endpoint all compact overlaps separated from zero have a strictly negative excess, stable on sufficiently thin fixed windows. The chord therefore gives strict compact domination at intermediate energies. [Finite-size identity](../../translated/PROOF.md)

[증명] Near zero at each intermediate energy, keep the matching canonical one-body potential. It has log-concave weight since \(2g_0+4k_0 h<0\); it satisfies the same interior row moment and variance bounds. The strongly concave shift trial \(z_r=e+evr/(2-v)\) has \(B(0)=B'(0)=0\) and \(B''(0)=v[(2e)^2-(2-v)^2]/(2-v)\). The derivative follows by differentiating the correlated Gaussian density at \(r=0\); its correlation derivatives are the products of the two centered normal coordinates and then of their centered squares. At \(r=0\) the tilted law factorizes. Thus the identity uses only \(m=2e\) and \(v\), including for the quartic one-row tilt. The slope of the optimizing shift at zero is \(ev/(2-v)\), so the squared-gradient correction contributes zero to second order for this trial. The right endpoint of each row has directed \(v<2-2R\); this gives negative curvature at all intermediate energies. By analyticity a small zero-overlap neighborhood is covered. Near unit overlap use \(H((1-|q|)/2)<J(e)\), possible since the rates stay positive. Bounded-prefactor second moment and energy-and-margin amplification now follow exactly as at the fixed .75 slice. [Central moment identities](../../lower/continuation.md) · [Fixed-slice proof](PROOF.md)

[구간산술 인증] The two sign-cover implementations enclose every rational overlap from zero to the Hamming cutoff at both endpoints in each row. The saved tests replace the disagreement shift by its value plus .15 and force a negative test value to become positive at \(q=.91\) for each added endpoint. The highest-correlation quartic panels use 42 nodes in each of five coordinate bins in the primary rule and 32 in each of six bins in the second cover. The independent half-line integration solves for the one-body multiplier separately and re-evaluates the quartic test at every primary quartic-panel midpoint. [Endpoint generator](translations.py) · [Directed certificate](strong.py) · [Half-line check](translation_check.py) · [Table verifier](segments.py)

To reproduce, run \(\texttt{python -B translations.py FAMILY SIDE MODE}\) with FAMILY set to 0, 1, 2, 3 or 4, SIDE set to left or right and MODE set in order to propose, primary and replay. The left endpoint of family 0 is the .75 run of \(\texttt{strong.py}\). Run \(\texttt{python -B segments.py}\) and \(\texttt{python -B translation_check.py}\) to assemble the endpoint bounds and check the independent half-line quadrature. The extra scalar-Arb implementation accepts \(\texttt{QUARTIC_FAMILY}\) and \(\texttt{QUARTIC_SIDE}\) before invoking \(\texttt{python -B arb_replay.py}\).

## Higher-energy families and a quantified near-unit-overlap saving

[구간산술 인증] With \((L,R)=(.75,.7526)\), terminal margin .04 and \(k_0=.039\), the same argument gives \(J_R>.00168578066\). The still higher endpoint \(R=.7528\) uses terminal margin .05, \(k_0=.038\), \(g_0=-.32309\) and \(J_R>.00032815985\). This latter rate needs a sharper terminal estimate. The following test applies for \(q\in[.9997,1)\). For the finite model use Hamming counting in an arbitrarily small terminal neighborhood where its entropy is below \(J_R\), and use the subsequent estimates on the compact interval between the certified panels and that neighborhood.

[증명] Put \(\alpha=(1-q)/2,\ u=2\alpha,\ w=1-\alpha\). Let \(W(x)=\mathbf 1_{x\ge b}e^{l_0x+g_0x^2-k_0\psi(x)}\) and \(p(z)=E_{N(z,1)}W(X)\). Use the half canonical tilt on both replicas. In the agreement block let \(I(z)=E[\sqrt{W(X)W(Y)}]\) in the correlated Gaussian. If \(X\ge b>Y\) then \((\sqrt{W(X)}-\sqrt{W(Y)})^2=W(X)\). The same statement with the two coordinates exchanged and the exact square identity give
\[
 I(z)\le p(z)-E[W(X);\, X\ge b>Y].
\]
On \(|z-e|<s=.05\), the expectation on the right is at least
\[
 \sqrt{1-q^2}\,W(b)\phi(e+s-b)
 \int_0^3 \Phi\!\left(-t-(e+s-b)\sqrt{\alpha/(1-\alpha)}\right)\,dt .
\]
Indeed integrate \(X=b+t\sqrt{1-q^2}\) for \(0\le t\le3\). On this interval \(W(x)\ge W(b)\) by its checked positive logarithmic derivative, and \(b+3\sqrt{1-q^2}< e-s\). The conditional Gaussian \(Y\mid X=x\) gives the stated CDF bound, using \(qt\le t\). Log-concavity gives \(p(z)\le p(e)e^{e(z-e)}\), with equality in slope at \(e\). Hence the normalized logarithmic loss is at least the displayed integral lower bound divided by \(p(e)e^{es}\). For \(|z-e|\ge s\) one can omit this mismatch saving and retain the strong concavity displacement \(-s^2/2+\alpha e s\) from the tangent at \(e\), since \(s>\alpha e\).

[증명] For the disagreement block drop the factor \(e^{-k_0(\psi(X)+\psi(Y))/2}\le1\) and use the exponential test of \(X+Y\ge2b\). With \(l=l_0/2,\ g=g_0/2\) its optimized-shift contribution is bounded by
\[
 M_-=-b^2(1-4gu)/4+ubl-
       (u/4)\log[(1-2gu)(1-2g(2-u))].
\]
The required nonnegative auxiliary parameter satisfies \(b(1-4gu)-2ul\ge0\) on the range used. [Gaussian shift computation](../lower/PROOF.md)

[구간산술 인증] After adding the agreement block and undoing its single-state normalizer, put \(B=-J_R+H(\alpha)-\alpha\log p(e)+M_-\). For the outer shifts the upper is \(B-s^2/2+\alpha e s\). For the central shifts subtract \(w E[W(X);X\ge b>Y]/p(z)\) from \(B+e^2\alpha^2/2\). Eighty rational cells cover \([0,.00015]\) and 192 right-endpoint rectangles bound the decreasing \(t\)-integrand below. The upper on the pair excess is less than \(-.00030950\); changing the same test to omit its mismatch saving gives an upper greater than \(+.00033343\), so that test fails. At \(q=1\) the pair count is the single count. [Directed mismatch and control](tail.py)

[수치만] The particular .75 law with \(k_0=.025\), shifted without altering its centered distribution, gave a positive optimized four-moment upper trial on a correlated branch by .7507. Adding one bounded Gaussian test function to that dual lowered the trial but left it positive in the search at \(q=.86\). This is a limitation of the tested uppers and supplies no positive lower witness for the pair excess. The further certified intervals use a change of target law. [Bounded-probe optimizer](bump_search.py) · [Numerical trials](bump-search.log)

[증명] During the overlap checks for .7526, strict negativity of the curvature of the frozen canonical trial did not extend to all of \([0,.02]\). The final .7526 and .7528 runs use curvature only up to .01, then use the moment dual's value and derivative. Enlarging the quadrature order at large correlation supplies a uniform enclosure as the covariance approaches singularity. The terminal .7528 mismatch control is needed separately at the stated upper limit. [Corrected central and tail split](strong.py)

[구간산술 인증] A second terminal calculation replaces the 192-point decreasing lower sum by the antiderivative \(s\Phi(-s)-\phi(s)\), uses 121 overlap cells, and recomputes the one-body pressures. It gives an upper below \(-.00031810\); suppressing the mismatch term gives a positive trial exceeding \(+.00033259\). [Independent terminal check](tail_replay.py) · [Output](tail-replay.log)
