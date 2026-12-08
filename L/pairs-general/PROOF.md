# The marked-pair test near a weak pure-\(p\) admixture

**[Proof and certified interval arithmetic]** In the normalization \(\xi(q)=q^2/2+u q^p/p\), take \(u>0\) small at fixed integer \(p\ge4\). Let \(\Delta\) be the raw symmetric marked-pair exponent minus its product value at the annealed contact.

* For \(4\le p\le11\) and all sufficiently small \(u>0\), the test is strictly negative at every \(0<|q|<1\), both at total contact and at maxima contact. The bound extends to the finite one-sided endpoints as described below.
* For every \(p\ge12\) and all sufficiently small \(u>0\), the total-contact test is positive at \(q=1-3/p\). For \(p=12\), this holds throughout \(0<u\le1/200\), or \(1200/1201\le c<1\) in the original mixture. At \(u=1/250\), the normalized single-point complexity lies in \((.00000367278,.00000367280)\). At this same \(u,q\), the maxima-contact test is negative. These are tests at two different energy marks. For the maxima branch the weak-admixture gap test succeeds at every integer degree, as proved below.
* A positive value prevents the v2 remote-pair comparison from providing its required strict upper on that overlap. An additional restriction on the pair integral could still improve this comparison. The sign does not determine the quenched complexity.

All witnesses here are subground contacts, since \(u<p-3<W_p\) for sufficiently small \(u\). The limiting assertion holds separately at each fixed integer degree.

## Two-component reduction

Let \(r=1/p,\ a=pu,\ x=q^2,\ t=q^{p-2}\). Use \(y,z\) for the quadratic and the pure component of the normalized energy. The contact imposes
\[
 y=\frac{2+u}{2(1+u)},\qquad
 K=\frac zu=
 \begin{cases}
 (2+u)(1+2u-2ru)/[(1+u)(2+pu)] &\text{total contact in }u<p-3,\\
 2(\sqrt{1+(p-1)u}-y)/(pu)&\text{maxima contact in }u<p-3 .
 \end{cases}
\]
Put
\[
 w=2/(1+x),\quad B=r(1-t)/(1-x),\quad C=t/(1+xt),\quad
 V=1+x a B[2+ar(1+t)]/(1+ar)^2 .
\]
The symmetric conditional-value covariance, obtained by eliminating the two planar gradients, gives
\[
 \Delta=x\left\{ wy^2+aC K^2-\frac{(wy+aCK)^2}{w+aB+aC}\right\}-\frac12\log V. \tag{1}
\]
For example, the original unscaled conditional Schur denominator equals \(2/(1+x)+u(1-t)/(1-x)+pu t/(1+xt)\). The three terms come from the two marginal components and the gradient block. Equivalently, the braces are the minimum over \(h\) of \(w(y-h)^2+aC(K-h)^2+aBh^2\). The full quadratic coefficient is positive for interior overlap, including when \(C<0\), by the nonsingularity of the planar Gaussian covariance. The method checks actual signs at the given marks and retains the sign of \(t\) in an odd mixture.

For clarity, at \(p=12,u=.004,q=.75\) a direct inversion of the rational two-by-two conditional covariance, using a directed enclosure only for the final logarithm, gives
\[
 5.4903478101\,10^{-9}<\Delta_{\rm all}<5.4903478103\,10^{-9},
 \qquad
 -1.2555025380\,10^{-7}<\Delta_{\rm max}<-1.2555025378\,10^{-7}.
\]
An independent 80-digit solve with the six-by-six unreduced two-point jet gives the same values. [Directed calculation](obstruction.py) · [Numerical check](independent.txt)

## Third derivative test

The following expansions use \(a=pu\), with \(p,q\) fixed. Write \(\beta=(K-y)'(0)\). Direct differentiation of the preceding mark formulas gives
\[
 \beta_{\rm all}=-(1-2r)^2/2,\qquad
 \beta_{\rm max}=-(1-4r+5r^2)/4,\qquad
 y=1-ar/2+a^2r^2/2+O(a^3).
\]
For both branches the braces in (1) can also be written
\[
 aBy^2+aC(y-K)^2
 -\frac{a^2[By+C(y-K)]^2}{w+a(B+C)}.
\]
Their coefficients at orders one and two are \(B\) and \(-rB-B^2/w\). At order three one gets
\(5Br^2/4+B^2r/w+B^3/w^2+C(\beta+B/w)^2\).
The coefficients of \(V-1\) at orders one through three are \(2xB,\ xBr(t-3),\ xBr^2(4-2t)\). After subtracting half its logarithm, the linear term vanishes and the quadratic coefficient is \(x[rB(1-t)-B^2(1-x)]/2=0\). Consequently
\[
 \Delta=a^3 H+O(a^4),\quad
 \frac Hx=r^2 B(t-3/4)+r B^2[1/w+x(t-3)]
      +B^3[w^{-2}-4x^2/3]+C(\beta+B/w)^2. \tag{2}
\]
For fixed \(q=1-3r\) we have \(B=(1-t)/(6-9r)\) and
\[
 t=\exp\!\left[-3(1-2r)\sum_{j\ge0}(3r)^j/(j+1)\right].
\]
There are no singular quotients at \(r=0\). A geometric remainder bounds the displayed series, and Taylor's positive series with a geometric tail bounds the exponential's reciprocal. In 22 closed rational cells the interval algorithm proves \(H>.0001\) throughout \(0\le r\le1/12\) on the total branch. Assigning the stronger lower bound .0002 fails at \(r=31/384\). These bounds therefore imply the asserted obstruction for every integer \(p\ge12\). [Code](obstruction.py) · [Ledger](obstruction-ledger.json)

For the finite interval at \(p=12,q=3/4\), all inputs in (1) are rational functions of \(a\), except \(\log V\). With \(d=(V-1)/(V+1)\ge0\) one has
\(\frac12\log V\le d+d^3/[3(1-d^2)]\).
The resulting lower bound is rational with positive denominator. The exact numerator is divisible by \(a^3\). Bernstein coefficients of this quotient on \([0,.06]\) are all positive. A lower on the quotient divided by an upper on the denominator gives \(\Delta>.00003399 a^3\) on \(0<a\le.06\). This supplies a continuous interval in the original mixture parameter. At \(a=1/3\) the original pair function itself becomes negative. [Exact Bernstein coefficients and sign checks](obstruction.py)

## Degrees 4 through 11

Put \(d=1-x,\ v=r(1-t),\ k=1+xt,\ W=(1+x)/2\). The numerator of \(H/x\) over the positive denominator \(d^3k\) in the interior is
\[
 k\{r^2v(t-3/4)d^2+rv^2[W+x(t-3)]d+
     v^3[W^2-4x^2/3]\}+t(\beta d+vW)^2d. \tag{3}
\]
For each degree from 4 through 11, substitute \(q=\pm s,\ 0\le s\le1\), omitting the repeated sign for even degrees. Remove factors of \(s\) and \(1-s\) at the two endpoints using exact rational polynomial division until the remaining endpoint values are nonzero. The discarded factors are positive in the interior. All Bernstein coefficient lists of the remainder are strictly negative, after at most five subintervals. This proves the claimed interior sign of \(H\) over the continuum. The multiplicity at zero is two in (3), so \(H/q^4\) has a strictly negative limiting value there. At the positive endpoint (and the negative endpoint for even \(p\)) the multiplicity at \(s=1\) in (3) is three. There \(d^3k\) also vanishes to exactly order three, so \(H/q^4\) has a strictly negative finite one-sided limit. Including \(p=12\) in the total-branch test produces a positive coefficient evaluation at an actual subinterval endpoint. [Rational polynomial test](low_degree.py) · [Checks per degree](low-degree.txt)

For fixed \(p\), (1) is jointly analytic in \(a,q\) near \(a=0\) across the compact positive overlap interval, including \(q=1\): \((1-q^{p-2})/(1-q^2)\) has a removable singularity there. \(V=1\) and the Schur denominator \(w>0\) when \(a=0\). The maxima formula for \(K\) also has a removable singularity at zero. For all small \(a\), the expansion in \(q\) of (1) has vanishing constant, linear, quadratic and cubic coefficients: the \(q^2\) term vanishes at the prescribed contact mark, and all other powers below four vanish because the nonconstant inputs use \(q^2\) and \(q^{p-2}\) with \(p\ge4\), and the rate has an overall factor \(q^2\). One can verify the contact cancellation directly at \(x=0,t=0\) with \(w=2,\ B=r,\ C=0\): the limiting value of \(\Delta/x\) is exactly zero at \(y=(2+u)/(2(1+u))\). Dividing the jointly analytic expansion by \(a^3q^4\) is therefore legitimate, including at their intersection. The strict negative upper of \(H/q^4\) on the compact interval persists for all sufficiently small positive \(a\). The even case covers negative overlaps by symmetry.

For odd \(p\), compact subintervals away from \(q=-1\) follow identically. It remains to exclude a positive excess for \(a\to0,\ q\to-1\) simultaneously. Write \(\gamma=u/(1-x)\). The coefficients \(aB=\gamma(1-t)\) and \(aC=\gamma p t(1-x)/(1+xt)\) are analytic in \((|q|,\gamma)\) up to \(|q|=1\) for bounded \(\gamma\), because \((1-x)/(1+xt)=(1+|q|)/\sum_{j=0}^{p-1}|q|^j\). At this boundary \(w=1,\ aB=2\gamma,\ aC=-2\gamma,\ y=K=1,\ V=1+4\gamma\). Thus the extension of (1) is
\[
  2\gamma-4\gamma^2-\tfrac12\log(1+4\gamma).
\]
Its derivative equals \(-32\gamma^2/(1+4\gamma)\), strictly negative at every \(\gamma>0\). At \(\gamma=0\), \(\Delta/\gamma^3\) extends jointly continuously: the constant and its first two derivatives vanish identically along \(\gamma=0,\ |q|<1\) by (2) and \(a=p\gamma(1-x)\), hence at \(|q|=1\) by analyticity. The value at the corner is \(-32/3\). On any bounded closed interval of \(\gamma\) this gives a common negative neighborhood in \(|q|\) of 1 after division by \(\gamma^3\) near zero. Finally for \(\gamma\ge16,\ x\ge1/2,\ u\le.1\) and \(q<0\), dropping the nonpositive \(aC K^2\) and the subtracted square in (1) gives \(\Delta\le 1-\frac12\log(1+100\gamma/121)<0\), since \(y\le1\) and \(V\ge1+100\gamma/121\). This handles the singular endpoint at all relative scales. For fixed \(u>0\) the same upper converges to \(-\infty\) as \(q\downarrow-1\).

## Finite admixtures, an exact two-variable test

**[Proof and certified interval arithmetic]** For each of \(p=4,5,\ldots,11\), both contact branches satisfy the strict negative overlap inequalities on the full collar \(0<u\le1/2\). For \(p=4,6,8,10\) the calculation also covers every \(0<u<W_p\), including the exchange between the inner and outer optimizer. These inequalities include the quartic contact at zero; at an odd negative antipode the off-diagonal excess tends to minus infinity. [Two-variable formula](bicert.py) · [Parameter driver](finite_ranges.py) · [Certificate ledger](finite-ranges.csv)

To check the claim put \(K=z/u\) and rewrite (1) as \(\Delta=x Q-\frac12\log V\), where, with \(w=2/(1+x),\ h=pu t/(1+xt),\ b=u(1-t)/(1-x)\),
\[
 Q=\frac{wb\,y^2+wh(y-K)^2+hbK^2}{w+b+h}.
\]
This identity follows by expanding the square in (1). It also holds when \(h<0\) on the odd negative branch. Set \(d=(V-1)/(V+1)\ge0\); lower-bound \(\frac12\log V\) by \(\sum_{j=0}^{n-1}d^{2j+1}/(2j+1)\). The implementation uses \(n=4\) or \(8\) as recorded for each patch. All denominators are positive in its interior: the rational angular denominator is positive and \(w+b+h\) is the Schur denominator of a nondegenerate Gaussian jet. For fixed marks the resulting expression is a rational upper on the raw excess.

On the inner all-critical branch use \(S=u\); \(y\) and \(K\) are rational in \(S\). On the inner maximum face use \(S=\sqrt{1+(p-1)u}-1\), so \(u=S(2+S)/(p-1)\) and
\[
 K=\frac{2(p-1)}{p(2+S)}+\frac1{p(1+u)} .
\]
On the common outer branch use \(S=u,\ K=(1+u/p)/(1+u)\). For even \(p\), \(x=q^2\) is the overlap variable and \((1-t)/(1-x)\) is a polynomial in \(x\). For odd \(p\) use \(q=\pm v,\ 0\le v\le1\); \((1-t)/(1-x)=(1+q+\cdots+q^{p-3})/(1+q)\). Clear the explicitly positive denominators of \(xQ\) and the truncated log. Rational arithmetic verifies that the resulting numerator has an exact factor \(q^4S^3\); removing it covers arbitrarily small positive admixtures and overlaps. The upper and lower branches use the exact expressions for their corresponding marks. Remove any factors \(1-v\) introduced by the denominators at the negative antipode. These operations are exact polynomial divisions or positive sign-preserving factors on the requested open domain.

The code converts the remaining polynomial to the tensor Bernstein basis on rectangles. In one dimension the Bernstein coefficient in degree \(n\) at position \(k\) equals \(\sum_{i\le k}b_i\binom{k}{i}/\binom{n}{i}\) for monomial coefficients \(b_i\). Apply this map in each variable and subdivide by the exact de Casteljau rule if needed. A strictly negative maximum of the coefficients proves the strict bound on the whole rectangle. At the odd negative corner \(v=1,S=0\) the program also permits a zero coefficient bound provided all other mathematical corner coefficients are strictly negative; positivity of each active Bernstein basis function gives strict negativity everywhere except possibly that isolated excluded corner. An independent slice sweep rejects deletion of a cell in every patch. [Partition audit](verify_cells.py)

The even-degree outer checks reach rational right ends \(1.57,\ 5.738796,\ 10.860398,\ 16.6658\), respectively. The sign of \(T_p\) at each end is negative and its sign at \(p-3\) is positive, putting its unique root strictly between them. The inner intervals end exactly at \(u=p-3\) on both parametrizations. For \(p=4\), extending the outer interval to \(u=2\) yields an actual positive excess at \(q=.999\), certified from the logarithmic formula. The parameter bands beyond the odd-degree collars are treated by the separate closed-box calculations in [the parameter study](../general/PROOF.md).

## Positivity of both contact one-point rates

At the two contacts in the weak-admixture regime, \(R_f=2y+pz\) is in the Hessian bulk or on its upper edge. In normalized coordinates the one-point exponent is
\[
 J=\tfrac12\log((1+(p-1)u)/(1+u))
       +R_f^2/[4(1+(p-1)u)]-y^2-pz^2/(2u).
\]
On the maximum face \(R_f=2\sqrt{1+(p-1)u}\). Substituting the two displayed rational/radical formulas for \(z\) gives zero coefficients at orders zero, one and two. At order \(a^3\), with \(r=1/p\), the coefficients for the total contact and the maximum contact are respectively
\[
 -\frac{(2r-1)(3r-1)(8r^2-5r-1)}{24},\qquad
 \frac{13-36r+6r^2+172r^3-75r^4}{96}.
\]
They are positive for \(0<r\le1/4\): in the latter numerator, \(36r+75r^4\le9+75/256<13\). Thus the positive-annealed-rate assumption holds for each fixed \(p\) and sufficiently small \(u\).

## Maximum counts

**[Proof and certified interval arithmetic]** The same exact polynomial test (3) with \(\beta=\beta_{\rm max}\) passed for the 97 integer degrees \(4\le p\le100\); retaining both signs when \(p\) is odd gives 145 strictly negative polynomial tests. Each required one Bernstein cell after removing endpoint factors. The preceding analytic continuation and odd antipodal estimates show that for each such \(p\), and sufficiently small fixed \(u>0\), the maximum-contact pair bound is strictly negative on nonzero overlaps, with quartic behavior at zero. [Exact degree suite](maxima_degrees.py) · [Per-degree outcomes](maxima-degrees.csv)

**[Proof and certified interval arithmetic]** All higher integer degrees are covered as well. For \(q>0,\ p\ge100\), put \(k=-p\log q,\ 0\le r=1/p\le.01\). Then \(x=e^{-2kr},\ t=e^{-k(1-2r)}\). With \(h(v)=(1-e^{-v})/v,\ h(0)=1\), the divided coefficient in (2) has the regular representation
\[
 B=\frac{(1-2r)h(k(1-2r))}{2h(2kr)}.
\]
On \(0\le k\le16,\ 0\le r\le.01\), 114 closed rectangles certify \(H/x<-10^{-7}\) on the maxima branch. At each rational endpoint the program encloses \(e^{-v}\) by reciprocating a positive Taylor expansion, with range reduction by halving; \(h\) is decreasing by its integral \(\int_0^1 e^{-vs}\,ds\). The verifier independently reconstructs all vertical slices of the subdivision and rejects a deleted cell. A stricter proposed floor fails at \(k=31/2,r=1/200\).

For the rest of the positive axis use the identity
\[
 \frac Hx-C(\beta+B/w)^2=
 \frac{r^3(t-1)}{12(1-x)^3}
 \left[4x(3-2x)+4tx(x-3)+t^2(x^2+6x-3)\right].
\]
For \(k\ge16\) we have \(0<t\le x\le1\), \(t<.01\), and the bracket is at least \(4x-12tx-3t^2>3x\). Thus the term on the right is at most \(-r^3x/[5(1-x)^3]\le-x/(40k^3)\), since \(1-e^{-2kr}\le2kr\). On the other hand \(B\le r/(1-e^{-2kr})\le r+1/(2k)\) and \(|\beta|\le1/4\), \(w\ge1\). Hence \(C(\beta+B/w)^2\le t\). We have \(t/x=e^{-k(1-4r)}\le e^{-.96k}<1/(40k^3)\) for \(k\ge16\): \(k^3e^{-.96k}\) is decreasing there and \(e^{.96\cdot16}>e^{13}>(8/3)^{13}>40\cdot16^3\). The totals therefore have strictly negative sign throughout this half-axis. As \(q\downarrow0\) the same identity gives \(H/q^4\to-r^3\), since \(t=o(x)\). The certificate at \(k=0\) gives strict negativity at \(q=1\).

For every odd degree and \(-1<q<0\), one has \(-x\le t<0\), so the bracket displayed above is at least \(4x-3t^2>0\) and \(C<0\). Both terms on the right-hand expression for \(H/x\) are nonpositive, and the total is strictly negative. The argument at the odd antipodal boundary in the preceding section promotes this coefficient test to small fixed positive \(u\). In combination with the finite degree suite, every integer \(p\ge4\) is now covered for the maxima branch in a sufficiently small weak-admixture neighborhood. [High-degree verifier](high_maxima.py) · [Directed ledger](high-maxima-ledger.json)

For one such \(p,u\), hold the quadratic contact mark fixed and increase the energy. The identically zero quadratic coefficient at \(q=0\) holds for all pure marks in a neighborhood of the contact. Consequently the strict upper on \(\Delta/q^4\) persists on compact overlap intervals. For odd \(p\), near \(-1\) dropping the nonpositive pure term and the subtracted square gives \(\Delta\le1-\frac12\log V\to-\infty\) uniformly in these energy marks. The radial derivative increases immediately above \(2\sqrt{1+(p-1)u}\), giving a fixed strictly negative Hessian margin when the target energy is fixed above onset. The one-point exponent is positive by continuity. The robust-maxima Kac–Rice and Gaussian-enlargement argument of v2 consequently gives an \(\epsilon_{p,u}>0\) such that \(0<\underline S_{\max}\le\overline S_{\max}<\Sigma_{\max}\) on \((E_m,E_m+\epsilon_{p,u})\). In the odd case two nearly antipodal accepted maxima are excluded by the sign of their positive pure mark: on the \(C^3\) and bounded-\(M\) gates the pure field is Lipschitz with a fixed bound, while its values at antipodes have opposite signs. One can impose the bounded-\(M\) gate in the one-point formula by choosing a sufficiently large fixed bound conditional on the specified single-point jets: the complementary GOE norm is bounded in probability, the diagonal is fixed and the off-diagonal row has bounded norm in probability. The subground strict upper is the spectral theorem of v2. The assertion is pointwise in \(p,u\).

**[Proof and certified interval arithmetic]** At \(p=12,u=.004,c=1500/1501\), write the physical energy as \(E=\sqrt{2c}(y+z)\). At the fixed \(y=(2+u)/[2(1+u)]\) the normalized \(z\)-interval \([.0039592,.003962]\) contains the maximum contact. On this rectangle, the full even-overlap bound is \(\Delta\le-10^{-9}q^4\). To prove this, set \(t=x^5\) in (1) and lower-bound \(\frac12\log V\) by \(d+d^3/3\), \(d=(V-1)/(V+1)\). All remaining quantities are rational functions. Clear their positive denominators, divide the exact numerator by \(x^2\), and check strict negativity of every Bernstein coefficient on \([0,1]\) at each endpoint \(z\). Convexity in \(z\) extends the conclusion to the entire rectangle. Replacing the coefficient by .01 is rejected, and the actual logarithmic excess at \(q=3/4\) disproves the changed bound. For \(z>z_m=(2\sqrt{1+(p-1)u}-2y)/p\), the radial shift exceeds the Hessian edge. The marked one-point derivative in \(z\) is at most \(p[1/\sqrt{1+(p-1)u}-z/u]<0\). The exterior semicircle one-point rate at \(z=.003962\) exceeds \(0.00000039562\) by interval evaluation. Therefore throughout the physical energy interval
\[
 E_m=1.41652346565874675\ldots < E\le1.41652742087922,\qquad
 .00000039562<\underline S_{\max}(E)\le\overline S_{\max}(E)<\Sigma_{\max}(E).
\]
Here \(E_m\) is defined by the exact radical above. Positive typical counts put these energies at or below the ground depth, so the spectral upper is strict on this interval. This calculation does not assume the weak-admixture neighborhood for \(p=12\) already contains .004. [Standalone certificate](maxima_point.py) · [Result](maxima-point.txt)

## Interpretation and reproduction

The results identify the degree transition of the *raw remote-overlap test* in a neighborhood of the weak-admixture limit on the total-contact branch. A positive test marks a failure of the envelope used by that proof, including on a neighborhood of the displayed interior overlap by continuity. It does not give a lower bound on a weighted pair count or a counterexample to an exponent identity. The local maxima comparisons have been evaluated at their own contact energies.

Run `python3 -B obstruction.py` and `python3 -B low_degree.py` in this directory. Both use the Python standard library and supporting fixed-point/polynomial code in `../pairs/`. Run `python3 -B independent.py` with mpmath to repeat the six-dimensional numerical check. [Exploratory parameter scan](scan.csv) is numerical only and is not used in any proof.

The maxima-degree programs are `maxima_degrees.py` for the finite rational checks, `high_maxima.py` for the uniform high-degree strip, and `maxima_point.py` for the explicit physical-energy interval. Run each with `python3 -B`.
