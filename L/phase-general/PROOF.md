# The small quadratic-perturbation parameter

**[Proof and exact arithmetic]** Put \(u=p(1-c)/(2c)\). As \(u\downarrow0\), the existing raw pair comparison fails at the all-critical onset for every integer \(p\ge12\), on an open set of mixtures adjoining \(c=1\) for each fixed \(p\). This identifies a limitation of the remote comparison used for the weighted lower bound. For each \(4\le p\le11\) it succeeds uniformly across all nonzero overlaps in a collar \(0<u<\epsilon_p\). For the maximum-specific onset it succeeds there for every integer \(p\ge4\). No explicit common \(\epsilon_p\) is needed, and it can shrink with \(p\). The result for local maxima gives a nonempty open positive-count strict-separation interval above the maxima onset at each of these mixtures via the weighted-count implication in [the general proof](../general/PROOF.md). The interval endpoints beyond this collar statement are undetermined here.

## A uniform expansion for even degree

Use the normalization of equation (1) in [the general proof](../general/PROOF.md). Let \(x=q^2\), \(h=q^{p-4}\),
\[
 R=\frac{1-xh}{1-x},\quad R_4=\frac{1-h}{1-x},\quad
 S=\frac{1-xh^2}{1-x},\quad U=R-h/2,\quad d=\frac{u}{1+u},\quad \eta=z-d .
\]
For even \(p\), all three quotients extend as polynomials in \(x\) on \([0,1]\); \(R_4=0\) for \(p=4\). For any \(p\ge4\) these expressions also apply at fixed \(0<q<1\). For sufficiently small \(u\), the all-critical onset is on the interior branch. Its pure-component mark is
\(z_a=(2+u)u[1+2(p-1)u/p]/[(1+u)(2+pu)]\). The maximum-specific onset is on the face with \(z_m=[2\sqrt{1+(p-1)u}-(2+u)/(1+u)]/p\). The two expansions have \(\eta=\alpha u^2+O_p(u^3)\), where
\[
 \alpha_a=-\frac{(p-1)(p-4)}{2p},\qquad
 \alpha_m=-\frac{(p-1)(p-5)}{4p}.
\]
Write \(L=uR(2+u+uxh)/(1+u)^2\), \(T=2/(1+x)+pu xh/(1+x^2h)+uR\), \(D=1/(1+x)+R_4\). Completing the square in the planar Schur term of (1), or multiplying through by its positive denominator, gives the identity
\[
\frac{\Delta}{q^4}
 =L^2 J(xL)-\frac{d^2}{2}\left[\frac1{1+x}+S\right]
 +\frac{p\eta^2h}{u(1+x^2h)}
 -\frac{x}{T}\left[\frac{p\eta h}{1+x^2h}-dD\right]^2,\qquad
 J(t)=\frac{t-\log(1+t)}{2t^2}.
\]
At zero \(J(t)=1/4-t/6+O(t^2)\). To extract coefficients use \(L=2Ru+R(xh-3)u^2+O(u^3)\), \(D/(2/(1+x))=U\). The coefficient of \(u^2\) cancels identically: \(R^2-\tfrac12[1/(1+x)+S]-xD^2(1+x)/2=0\), which follows on substitution of \(R,R_4,S\). The resulting coefficient of \(u^3\) is
\[
 C_p(x,h,\alpha)= R^2(xh-3)-\frac43 xR^3+\frac1{1+x}+S
   +xU^2\left[\frac4{1+x}+R\right]
   +\frac{p h}{1+x^2h}(\alpha+xU)^2.
\]
For each fixed even \(p\), the expansion \(\Delta/q^4=u^3C_p+O_p(u^4)\) is uniform on \(0\le x\le1\). All denominators in the identity after extracting the removable factor in \(\eta^2/u\) are bounded away from zero on this compact set for small enough \(u\). At a fixed positive \(q<1\) the expansion is valid also at odd \(p\).

For a check at \(p=4\) the respective coefficients reduce to
\[
 -\frac{x^3+x+12}{12(1+x^2)},\qquad
 -\frac{16x^3-128x+165}{192(1+x^2)}.
\]
Both are strictly negative for \(0\le x\le1\).

For each even \(p\le100\) put \(\alpha=A/B\) in lowest terms and multiply \(-C_p\) by \(12 B^2(1+x)(1+x^2h)>0\). This gives an integer polynomial \(N(x)\). The test computes the coefficients of \((1+t)^n N(t/(1+t))\) and certifies strict positivity on \([0,1]\) when all its coefficients are positive, with a split into two equal intervals if necessary. The endpoint coefficients give strictness also at \(0,1\). All 49 maximum-specific cases and the four total cases \(p\le10\) pass, using at most two intervals per polynomial. Compactness and the uniform Taylor remainder give a collar of \(u=0\) for each such test. Changing \(\alpha_a\) from zero to one at \(p=4\) makes \(N(0)=-36\), and the same test rejects the input. [Coefficient checker](collar.py) · [49-degree results](bernstein.csv)

At the maxima onset \(P>E_m\) and \(\Sigma_{\max}(E_m)>0\) for \(0<u<W_p\) by the ground-depth criterion and the concavity calculation in spherical v2. At fixed such \(u\) where the comparison just proved is strictly negative after division by \(q^4\), take the same quadratic mark \(m=a_c\) and increase the total energy by a small positive amount. The coefficient expression for \(\Delta/q^4\) before Taylor expansion is continuous jointly in \(z,x\), including \(q=0\), at fixed even \(p,u\). The positive single-state exponent persists. The strict spectral gap for a maximum, \(pE-(p-2)ga_c>2\sqrt{B_{\rm sph}}\), holds because the onset lies on the face for small \(u\). This supplies positive typical counts by the fixed-mark lower bound, while the spectral upper gives strict loss up to \(P\). The same marks give the local matched cubic at each certified maxima onset by the general weighted-count lemma. For the total collar at even \(p\le10\) the uniform negative contact test gives the all-critical matching by that lemma.

## A positive comparison on an open region for every degree from twelve on

For \(12\le p\le99\), [obstruction.csv](obstruction.csv) gives a rational \(0<q<1\) for each degree with \(C_p(q^2,q^{p-4},\alpha_a)>0\) by exact arithmetic. The floating search only selects each rational point; the actual signs use its exact fraction. A second implementation directly inverts the unscaled symmetric two-by-two value covariance after planar-gradient conditioning and evaluates the logarithmic cost with directed rational intervals. It obtains \(\Delta(q)>0\) at \(u=2^{-19}\) for all 88 of these rational witnesses. At fourteen marks it compares this unreduced formula to the limit coefficient at \(u=2^{-34}\) and rejects reversal of the predicted sign. [Finite and asymptotic checks](obstruction.py)

For \(p\ge100\) take \(q=1-2/p\), \(x=q^2\). Then \(x>24/25\) and \(1/8<h<1/6\). Indeed \(-t/(1-t)\le\log(1-t)\le-t\), so \(-2<\log h\le-2+8/p\le-48/25\); finite exponential-series bounds give \(e^2<8\) and \(e^{48/25}>6\). Thus
\[
 \frac{R}{p}\le\frac{1-(24/25)/8}{4-4/100}=\frac29,\qquad
 \frac{|\alpha_a|}{p}\ge\frac{(1-1/100)(1-4/100)}2>\frac{19}{40}.
\]
Since \(U=R-h/2>0\), the square in the last positive term of \(C_p\) is at least \(p^2(19/40-2/9)^2\). Combining \(-4xR^3/3\) with \(xU^2 R\) gives \(x[-R^3/3-hR^2+h^2R/4]\). Dropping positive terms from the rest of the expression therefore gives
\[
 \frac{C_p}{p^3}\ge
 \frac{1/8}{7/6}(19/40-2/9)^2
 -\frac{(2/9)^3}{3}-\frac{19(2/9)^2}{600}
 =\frac{4547}{2799360}>0.0015 .
\]
This also covers odd degrees, since the obstruction occurs at a fixed positive overlap. For every fixed \(p\ge12\), taking \(u>0\) sufficiently small preserves strict positivity. This range is within \(0<u<W_p\). Thus the raw sufficient condition for the remote part of the weighted second moment does fail there; this sign does not establish failure of other lower-bound constructions or of the proposed quenched asymptotic.

## The odd-degree antipodal layer

**[Proof and exact arithmetic]** In addition to the even degrees above, the two collars hold for the all-critical onset at \(p=5,7,9,11\) and for the maximum-specific onset at all odd \(5\le p\le99\). Thus the small-\(u\) all-critical contact test has a sharp degree division: it passes for \(4\le p\le11\), and fails for every \(p\ge12\). For maxima it passes for all \(4\le p\le100\). These are pointwise collars for the raw comparison. The corresponding quenched statements on the passing side follow by the weighted-count argument.

For odd \(p\) the polynomials in the coefficient computation are now in \(q\). For \(s=1+q\), \(sR=1+q+\cdots+q^{p-3}\), while \(sU=sR-sh/2\). Multiplying \(-C_p\) by the positive factor
\[
 12 B^2(1+q^2)\frac{1+q^p}{1+q}\,(1+q)^3,\qquad \alpha=A/B,
\]
gives an integer polynomial. Its sign at \(-1\) refers to the renormalized limit. [The odd-degree check](odd_collar.py) applies the positive-axis coefficient test to \(q\in[0,1]\) and \(q\in[-1,0]\) separately and verifies the unfactored identity at two rational points of opposite signs at each mark. [All 52 certificates](odd-bernstein.csv) give strict positive minima on both halves. On compact subsets bounded away from \(-1\) the analytic expansion in \(u\) is uniform. An additional argument is necessary as \(q\to-1\), since \(uR\) is then no longer small.

Put \(t=1+q\), \(w=u/t\), and write \(B_p(q)=(1+q^p)/(1+q)\). In the unreduced right side of equation (1) of the general proof, substitute \(u=wt\) and \(z=u\,b(u)\) where \(b(0)=1\) is analytic at both onsets. At \(t=0\), \(tR\to1\), \(B_p(q)\to p\), \(j\to1\), and \(1+q^p=t B_p(q)\). In particular \(p u q^{p-2}/(1+q^p)\to-w\) and \(uR\to w\). The positive gradient denominator \(T\) in (1) becomes \(1-w+w=1\). All terms now extend real-analytically across \(t=0\) for \(0\le w\le4\), and the logarithm argument there is \(1+2w>0\). Thus the actual pair excess has continuous extensions
\[
 \Delta(0,w)=w-w^2-\tfrac12\log(1+2w),\qquad
 \partial_w\Delta(0,w)=-4w^2/(1+2w).
\]
Here the arguments of \(\Delta\) are \((t,w)\). For any fixed \(t>0\) near zero the earlier expansion shows three vanishing Taylor coefficients in \(w\), through order two. By continuity the same coefficients vanish at \(t=0\). Taylor's integral remainder therefore extends \(\Delta(t,w)/w^3\) continuously to all of \(t=0,\ 0\le w\le4\). On that face the ratio equals \(-4/3\) at \(w=0\) and is strictly negative at every \(w>0\) by the displayed derivative. Compactness gives strict negativity for all sufficiently small \(t\ge0\) and positive \(w\le4\).

For \(w\ge4\) use the original expression (1). Its log term is nonpositive, since \(\lvert \xi'(q)\rvert/A\le\lvert q\rvert\), and \(-Z^2/T\le0\). Choose \(t,u\) sufficiently small that \(2j^2/(1+x)\le2\), \(p\lvert q\rvert^{p-2}/B_p(q)>7/8\) and \(b(u)^2>7/8\). The remaining terms in \(\Delta/q^2\) are bounded above by \(2-(7/8)^2w<0\). This argument does not assume \(w\) bounded. The two regions together complete the odd-degree check, including arbitrarily small antipodal separation. As a numerical check, 18 independent evaluations of the original two-by-two Schur expression at \(t=2^{-38}\) agree with the displayed limit to \(10^{-6}\). For the fixed-\(u\) positivity interval of maxima, continuity in energy is required only on the attainable compact set away from \(-1\); the Lipschitz exclusion of antipodal pairs uses the strict positivity of the pure-component mark.

## Maxima at all larger degrees

**[Proof and interval certification]** For each integer \(p\ge4\) there is \(\epsilon_p>0\) such that the maximum-specific contact condition and its consequences above hold at all \(0<u<\epsilon_p\). Here is the remaining proof for \(p\ge100\).

At negative overlaps of odd degree, \(h<0\) and \(1+x^2h>0\). Removing the square term of \(C_p\) leaves, by direct simplification,
\[
 -\frac{(1-xh)\mathcal W(x,h)}{12(1-x)^3},\qquad
 \mathcal W=h^2x^3+6h^2x^2-3h^2x+4hx^2-12hx-8x+12 .
\]
The polynomial satisfies \(\mathcal W\ge12-11x\ge1\): the two linear terms in \(h\) combine to \(4(-h)x(3-x)\ge0\). The omitted square has a nonpositive coefficient. Thus \(C_p<0\); the same antipodal joint-limit argument above applies at odd degrees.

For \(0\le q\le1\) set \(a=p(1-x)\), \(t=1/p\). If \(a\ge40\), the bounds \(h=x^{(p-4)/2}\le\exp(-0.48a)\), \(R\le(p-2)/2\) give \(0\le U\le p/2\) and \(|\alpha_m+xU|\le p\). The bound on \(R\) is the mean-value inequality for the power \(x^{(p-2)/2}\). Hence multiplying the positive square term by \((1-x)^3\) gives a quantity at most \(h a^3\). Differentiation shows \(h a^3\le 40^3e^{-19.2}<0.001\); the final exponential inequality uses a finite positive Taylor sum. In particular \(0\le h<0.01\) and \(\mathcal W\ge4-12h-3h^2>3\). The negative term times \((1-x)^3\) is at most \(-0.99\cdot3/12\), which proves the tail sign.

It remains to check the compact rectangle \(0\le a\le40\), \(0\le t\le1/100\). Write \(x=1-at\),
\[
 B(z)=-\log(1-z)/z,\quad G=(1/2-t)B(at),\quad
 h=e^{-a(1/2-2t)B(at)},\quad r=G\,\frac{1-e^{-aG}}{aG},
 \quad v=r-th/2,\quad \beta=-(1-t)(1-5t)/4 .
\]
Both divided functions take limiting value one at zero; \(B(z)\) is increasing by its power series, and \((1-e^{-y})/y=\int_0^1e^{-ys}\,ds\) is decreasing. For \(t>0\), \(r=R/p\), \(v=U/p\), \(\beta=\alpha_m/p\). As \(S=(1+h)R-h\), substitution and collection of the two cubic terms give the continuous extension
\[
 \frac{C_p}{p^3}=
 -\frac{x r^3}{3}-3tr^2+\frac{x r t^2 h^2}{4}
 +\frac{t^3}{1+x}+t^2[(1+h)r-th]
 +\frac{4xtv^2}{1+x}+\frac{h}{1+x^2h}(\beta+xv)^2 .
\]
All inputs and endpoints are rational enclosures. For \(0\le y\le64\), compute the exponential enclosure at \(y/128\) by the even and successive odd sums of the alternating Taylor series, through degrees 22 and 23, then raise the interval to the power 128. The logarithm uses the directed rational series of the phase checker. Monotonicity evaluates the two divided functions on full intervals including their removable limits. Splitting the rectangle until its upper bound is negative uses 556 leaves. The largest upper endpoint is smaller than \(-0.00000028534986232\). An exact rational sweep checks both directions of each strip and rejects a missing interior rectangle. Multiplying the final square by four produces an actual positive value above \(0.00021230179847\) at \(a=10,\ t=1/200\). Twelve exact rational evaluations of the original coefficient at positive integer degrees agree with the compactified checker. [Continuum checker](large_max.py) · [Computed enclosures and controls](large-max.json)

For reproduction run `python3 -B collar.py`, `python3 -B odd_collar.py`, `python3 -B obstruction.py`, and `python3 -B large_max.py` in this directory. Each program uses standard-library Python and the independent integer interval library in `../phase/`. All certificate data are regenerated from the formulas.
