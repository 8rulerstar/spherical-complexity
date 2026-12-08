# Direct depth .757 and translated high-overlap gates

[증명 / 구간산술 인증] At \(e=.757\) for the [compact quartic field law](../deeper-gate/p757/single.log), the conditional exponent of partners on \(.98\le |q|\le .99998\) is below .001075. The tagged single rate exceeds .001103898311. The remaining Hamming tail costs at most \(H_2(.00001)<.000126\). Thus this high-overlap segment has a strict second-moment gap. Two implementations certify the finite bound. The second one gives an upper .001034964632 on the same 7,605 cells tiling the domain. [Primary result](flip757.log) · [Independent result](replay757.log)

[증명 / 구간산술 인증] For the older .755 field law, translated to depth .7555 with the centered targets and Rayleigh value fixed, the corresponding upper is .000700 on the same range, whereas the translated single rate exceeds .000724. At \(|q|\ge .988\) the base conditional partner exponent for \(0<f=(1-|q|)/2\le .006\) is strictly negative, including arbitrarily small fixed \(f\). This latter bound transfers to **every upward translation of this particular law with positive single rate**. These are high-overlap statements; a full count needs its central and middle comparisons as well. [Primary translated bound](flip7555.log) · [Independent translated bound](replay7555.log) · [Negative outer bound](outer.log)

## Using the partner's energy on the flipped block

[증명] Use the [one-state regression and Jensen flip-set bound](../deep-cover/PROOF.md). In its notation, a site of sign \(s\) has aligned broadened Gaussian mean
\[
 M_s=s[(1-2f)x+2fr(1+a(x-m)/v)]+(1-s(1-2f))T
\]
and variance \(Q=4f(1-f)\), given the common shift. For the direct law take \(e=.757,\ m=1.514,\ b=.0527,\ L=8.5,\ a=-.13848\), \(v\in[.5508899999997,.5508900000001]\). The log field density relative to \(N(e,1)\) on \([b,L]\), up to a constant, is \(l t-.124987897809t^2+.08322t^3-.01485t^4\), \(t=(x-m)/.7\), with \(l\in[.24065212115793,.24065212115800]\) fixed by the mean. Narrowly gate the tagged histogram at this law. The additional gate keeps the one-body exponent, and can be removed when using the middle and central pair uppers.

[증명] For a partner of the same energy, symmetry \(t^tAu=u^t At\) makes the two sums of the aligned fields over the flipped sites equal. Indeed the difference of their signed sums over the full cube is zero, while their ordinary sums differ by \(n(m_t-m_u)\). The difference on the negative block is half this last quantity. Narrow energy windows allow an arbitrarily small error per site in the identity. The two added rank-one Gaussian noises in the broadening step change the block sum by at most \(nf\epsilon\) on their coordinate sup-norm event. Thus, for either \(\lambda=0\) or \(\lambda=1.5\), one can multiply every flipped-site weight by \(\exp[\lambda(Y-x)]\), where \(Y\) is the partner's aligned Gaussian variable. The global multiplier costs zero at vanishing tolerance. Its one-site integral is
\[
 P_{-,\lambda}(x)=\exp\{\lambda(M_- -x)+\lambda^2Q/2\}
                  \Phi((M_-+\lambda Q-b)/\sqrt Q).
\]
Use the very same unaltered \(P_+=\Phi((M_+-b)/\sqrt Q)\) on the agreeing block. The entropy generating parameter for the empirical flipped-site mean remains \(\alpha\in\{0,.25,.5,1,2,4,-1,-3\}\). Jensen gives the partner upper
\[
 H_2(f)-(1-f)E_\mu(1-P_+)
 +f\min_{\lambda,\alpha}\log E_\mu[e^{\alpha(x-m+r)}P_{-,\lambda}(x)]-T^2/2.
\]
All parameters belong to fixed compact ranges in this cover; \(\lambda=0\) gives the more elementary estimate. Taking tolerances to zero is valid with an unbounded Gaussian \(Y\), since this last weight has a finite Gaussian integral for either fixed linear multiplier. The actual field law of the partner need not be replaced with an independent copy of the tagged law.

## Numerical enclosures and controls

[구간산술 인증] Both verifiers cover \(f\in[.00001,.01],\,r\in[-7,1.462],\,T\in[0,.35]\). Values outside the shift range are handled as in the [base comparison](../deep-cover/PROOF.md). At \(f<.00001\) Hamming counting gives at most \(H_2(.00001)\) for the partner exponent even when \(nf\) is bounded. For a shifted threshold .00060 at the direct law, the independent evaluator encloses the actual estimator above .00070806 on the point \(f=.01,r=1.2927,T=.1176\). The .7555 translation fails the shifted threshold .00030 at \(r=1.2887,T=.11803\).

[구간산술 인증] The [primary](flipmean.py) recalibrates the direct [histogram](hist757.py) and adds the tilted negative Gaussian probability and its exponential prefactor. It evaluates the exponential by a degree-ten Taylor polynomial at \(x/256\) and eight outward squarings with an \(8\cdot10^{-15}\) upper guard on the polynomial. The modulus of each input \(x\) is below 51, so the analytic remainder before squaring is at most \(e^{.2}(.2)^{11}/11!\); the Horner binary64 rounding bound is below \(6\cdot10^{-15}\) there. The calibrated variance and all Gaussian CDF tables have outward enclosures. The [alternate](flip_replay.py) uses trapezoidal histogram enclosures on a distinct mesh, a finer Arb CDF table, and explicit outward interval arithmetic throughout each site integral, including each operation of the exponential approximation. It reconstructs the subdivision independently. For its Taylor polynomial the coefficients are interval-enclosed and the \(2\cdot10^{-15}\) guard covers the analytic remainder. No floating stationary-point fit is needed in either global certificate. [Direct cells](flip-.757.csv) · [Translated cells](flip-.7555.csv)

## Translations and the restricted range with negative partner exponent

[증명] Translating both field laws down by \(\epsilon=m-m'\ge0\) preserves \(r,\ x-m\). In the formula for \(P_+\) and the shifted CDF in \(P_{-,\lambda}\), the translation equals \(T'=T+\epsilon\). The exponent factor uses \(M_--x\), invariant after this same change. In \(0\le T'\le.35\), the relative Gaussian cost adds at most \(.35\epsilon\), while the single rate gains \((m+m')\epsilon/4\). For \(T'<0\), each trial is increasing in the shift because both the positive exponential weight and positive Gaussian survival increase for \(\lambda\ge0\); compare the zero shift and drop the nonpositive Gaussian cost. For \(T'>.35\), the unweighted bound is \(H_2(.01)-(.35-\epsilon)^2/2\), which is smaller than the translated single rate: at zero the gap is strict, and its growth is at most \(.35\epsilon\). This applies to the direct law throughout \(.73065<e'\le.757\), where its translated margin stays positive. At base depth .755 the same argument applies as in its separate note. This conclusion covers the terminal overlap range only.

[증명] For upward translations of the older law let \(\xi=2(e'-.755)\); then the latent penalty for \(T'\ge0\) is at most \(-T'^2/2-\xi T'\). This term is used in the .7555 verifier. Relative to the translated single rate, its derivative with respect to \(\xi\) is \(e'-T'>0\) throughout \(0\le T'\le .35\); the endpoint estimate therefore covers all intervening upward shifts. At \(T'<0\) compare with zero shift while retaining only a nonpositive shift cost. When \(T' > .35\), the original Gaussian tail only becomes smaller.

[증명 / 구간산술 인증] An even simpler estimate, using the original physical gate without a partner energy multiplier, gives a negative partner exponent on \(0<f\le .006\) at .755. For \(f\le .00001\), the unshifted unaligned conditional row mean is at least \(.05480617\) by monotonicity in \(x\), using the extreme \(r=-7\). For \(T\le .03\), the negative-block Gaussian mean is below the cutoff by more than .049 and \(f\log P_-\le-(.049)^2/8\). For \(T>.03\), its shift cost exceeds \((.03)^2/2\). Both exceed \(H_2(.00001)\) in magnitude. On \(.00001\le f\le .006\) a 3,196-cell [directed cover](outer.py) and a separate interval evaluator give respective supremum uppers \(-.00001000097\) and \(-.0000484587\). At the diagonal \(f=0\) there is one identical configuration. Spin reversal covers the opposite end. The same conditional upper holds at every upward translation because the extra latent cost is nonpositive for \(T'\ge0\), and negative shifts are dominated by zero shift. Consequently no high-overlap obstruction with \(|q|\ge .988\) occurs for this family anywhere before its single rate vanishes. [Outer cells](original-tail.csv) · [Witness against the strengthened outer estimate](outer.log)

[수치만] The .7557 trial with the positive linear flip weight and the indicated primary mesh did not certify the entire interval down to \(q=.98\). Its upper reached .000400001 on a box near \(f=.01,r=1.29084,T=.13016\), exceeding the trial threshold .00040. This is an obstacle for that finite test, not a proof of positive pair excess. The separate [floating variance-and-energy trial](moment_trial.py) gives a base .755 conditional upper around .000313 at the stationary point \(f=.01\), before the upward-translation shift saving. It does not certify the outer supremum. The direct .757 target uses its own row law. [Stopped refinement](flip7557.log)

    python -B hist757.py
    python -B flipmean.py .757
    python -B flip_replay.py .757
    python -B flipmean.py .7555
    python -B flip_replay.py .7555
    python -B outer.py
