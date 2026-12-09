# Conditional partners for a tagged Jacobi bond

[증명] Let \(A\) be full GOE with off-diagonal variance \(1/n\), \(u=\mathbf1/\sqrt n\), and \(h_i=\sqrt n(Au)_i\). Write \(m=\langle u,Au\rangle\), \(v=\|Au-mu\|^2>0\), \(w=(Au-mu)/\sqrt v\), \(V=\{u,w\}^\perp\). In addition to a tagged field histogram about a probability \(\mu\) supported on \([b,L]\), condition on
\[
 w^tAw=a,\qquad \|P_V Aw\|^2=\tau,\qquad 0<\tau\le1.
\]
The finite-\(n\) interpretation disintegrates with respect to both continuous scalar variables. Open gates about the target recover the rates by continuity. The single-state cost for the bond is \((\tau-1-\log\tau)/2\) per coordinate, since before imposing the bond \(n\|P_VAw\|^2\sim\chi^2_{n-2}\) independently of the preceding fields and scalar diagonal. Narrowing a neighborhood of the tagged empirical law of an attaining compact row saddle costs zero in its one-body exponential rate. If the target is \(\tau=1\), the bond may simply be omitted and treated by the ordinary Gaussian column. For a one-sided open gate at 1 the same rate follows by taking an interior value up to 1.

## Angular coupling and matrix regression

[증명] In the orthogonal decomposition \(u,w,V\), fixing \(Au\) fixes the initial column, leaving the independent GOE compression on \(u^\perp\). Subsequently fixing \(a,\tau\) leaves the block \(G=P_VAP_V|_V\) an independent GOE on \(V\), with original entry normalization \(1/n\). The vector \(\xi=P_VAw\) is uniform on the radius-\(\sqrt\tau\) sphere in \(V\), independent of \(G\). For a second spin \(y_i=s_i/\sqrt n\) write \(f=\#\{i:s_i=-1\}/n,\ q=1-2f,\ Q=1-q^2,\ r=m-\operatorname{mean}_{s_i=-1}h_i\), and put
\[
 \alpha=\langle y,w\rangle=2fr/\sqrt v,\quad z=P_Vy,\quad R=\|z\|^2=Q-\alpha^2.
\]
The unaligned partner row has deterministic mean \(q h_i+2fr[1+a(h_i-m)/v]\). Its centered vector in row units is
\[
 \sqrt n[\alpha\xi+(\xi^tz)w+Gz].
\]

[증명] Enlarge the probability space with an independent \(U=\chi_{n-2}/\sqrt n\). Then \(\xi'=U\xi\) is \(N(0,\tau P_V/n)\) independently of \(G\). For \(|U-1|\le1/n\), replacing \(\xi\) by \(\xi'\) alters the maximum absolute row error by at most \(\sqrt{\tau/n}(|\alpha|+\sqrt R)\). Indeed each coordinate of a unit vector is bounded by one and \(|\xi^tz|\le\sqrt{\tau R}\). The original partner event is independent of \(U\). Multiplying its probability by \(\Pr(|U-1|\le1/n)\) therefore bounds it by the broadened event probability with that row tolerance, including linear block sums with their corresponding tolerance. Direct application of Stirling's formula to the chi density on this interval gives \(\Pr(|U-1|\le1/n)=\Theta(n^{-1/2})\). The change of law has zero exponential cost. This works for each tagged field vector and each partner.

[증명] Set \(D=R+\tau\alpha^2=Q-(1-\tau)\alpha^2\). The Gaussianized centered row vector has covariance
\[
 C=D P_V+zz^t+\tau\alpha(zw^t+wz^t)+\tau Rww^t.
\]
The difference between \(D I+(z+\tau\alpha w)(z+\tau\alpha w)^t\) and \(C\) is
\[
 Duu^t+\big[(1-\tau)R+\tau(1+\tau)\alpha^2\big]ww^t.
\]
Both coefficients are nonnegative on the asserted range. Add the corresponding independent centered rank-one Gaussian noises. Their maximum row error tends to zero in probability uniformly for bounded \(h_i,m,1/v\), since \(u_i=1/\sqrt n\) and \(w_i=(h_i-m)/\sqrt{nv}\). For any fixed positive tolerance, their favorable event has probability tending to one independently of the original variables. This gives a probability upper via relaxed row cutoffs and block sums. No comparison of unrestricted Gaussian orthant probabilities under mere covariance order is used.

[증명] After this broadening there is one independent shift \(T\sim N(0,1/n)\) and independent row noises \(N(0,D)\). In aligned row coordinates \(D\) is unchanged and the site mean at \(h_i=x,\ s_i=s\) is
\[
 M_s(x)=s\{qx+2fr[1+(a-(1-\tau)T)(x-m)/v]\}+(1-sq)T.
\]
The shift multiplying \(x-m\) follows from \(z+\tau\alpha w=y-qu-(1-\tau)\alpha w\). Both signs of \(T\) enter the estimate.

## Partner sum

[증명] By \(y^tAu=u^tAy\), the sum of the differences of the aligned partner and tagged fields over the flipped sites equals \(n(m_y-m)/2\). At equal limiting energy it is \(o(n)\) in shrinking windows, also after the broadenings above. For a bounded multiplier \(\lambda\) of this identity define
\[
 P_+=\Phi((M_+-b)/\sqrt D),\quad
 P_{-,\lambda}=\exp[\lambda(M_--x)+\lambda^2D/2]\,
 \Phi((M_-+\lambda D-b)/\sqrt D).
\]
Fix a bin of the parameter \(r\); in this bin multiplying flipped sites by \(\exp[\theta(x-m+r)]\) has vanishing rate loss when the bin width tends to zero. At fixed \(r,T\), for any \(z_0>0\), the coefficient bound on flip sets gives
\[
 -f\log z_0+\int\log(P_+(x)+z_0 e^{\theta(x-m+r)}P_{-,\lambda}(x))\,d\mu(x)-T^2/2.
\]
One can choose any finite menu of \(\theta,\lambda,z_0\) for this upper. The scalar integral over \(T\) costs \(T^2/2\); outside a compact region drop the partner tests to use \(H_2(f)-T^2/2\). Histograms can be gated using a common finite mesh of bounded continuous test functions by compactness. The fixed lower cutoff on \(f\) makes \(D\ge\tau Q>0\) uniformly. All coefficient tests then vary continuously on the compact parameter set. This establishes a uniform upper in the order \(n\to\infty\) followed by gate widths tending to zero. Spin reversal covers negative overlap.

[증명] Jensen's inequality for the displayed logarithm and optimization over \(z_0\) give the simpler upper
\[
 H_2(f)-(1-f)E_\mu(1-P_+)
 +f\min_{\theta,\lambda}\log E_\mu[e^{\theta(x-m+r)}P_{-,\lambda}(x)]-T^2/2.
\]
Take its supremum over \(r,T\) with \(r\in[m-L,m-b]\), \((2fr)^2/v\le Q\). In the example below \(|T|>.35\) gives \(H_2(.01)-.35^2/2<0\) before introducing multipliers. For \(f<10^{-5}\), unrestricted counting bounds the partner exponent by \(H_2(10^{-5})<.000126\), including the diagonal.

## Numerical example

[구간산술 인증] For the [depth .757 one-body row](../deeper-gate/p757/single.log), add the bond gate \(\tau=.99\). Its single rate is greater than .0010787303842. The [primary verifier](check.py) encloses the displayed Jensen bound on \(10^{-5}\le f\le.01\) by .001069968347, using 5,755 leaves. The direct Hamming bound covers smaller \(f\). This is a terminal-overlap calculation. A different bond or depth requires its own comparison to its single rate. [Profile and exact inputs](example757.json) · [Certificate log](example757.log)

[수치만] The [matrix test](geometry.py) checks the covariance difference for three bond values and both parts of the radial coupling against independent Gaussian draws. It rejects the altered substitution \(D=Q\) when \(\tau\ne1\). The empirical second moments are evaluated on the sphere with finite-\(n\) correction \(n/(n-2)\). [Output](geometry.log)

    python -B geometry.py
    python -B check.py example757.json
    python -B replay.py example757.json


[구간산술 인증] On the [degree-six row law at depth .7578](../deeper-gate/polynomial/law.json) with the ordinary conditional Gaussian column, both codes cover \(.994\le |q|\le1\). At flip fraction from \(10^{-5}\) through .003 the largest tile uppers are .001649986827 (3,365 leaves) and .001649987291 (3,387 leaves). Both lie below the single rate .00167852327. The smaller fractions are covered by the Hamming bound. At \(f=.003,r=1.4,T=.0557\) the independent evaluator gives a lower .0015332487865 on the same estimator, which rejects the altered threshold .00132. [Direct check](example7578.log) · [Independent check](replay7578.log) · [Row parameters](example7578.json)

[구간산술 인증] Both verifiers operate on recursively subdivided closed boxes in the flip fraction, flipped-site field mean and latent shift, with both children sharing the exact same binary64 split value. The primary implementation integrates the row density on a midpoint mesh with the interval second-derivative remainder. The alternate uses an independent trapezoidal mesh and rounds every interval operation and summation tree node outwards. Its tabulated normal CDF has mesh .0004. The positive and negative row numerators interpolate their corners because they are separately affine in each parameter at fixed field value. The Gaussian variance is bounded by intersecting \(Q-(1-\tau)\alpha^2\) with \([\tau Q,Q]\). The alternate also encloses both sides of the estimator at a point, where a deliberately shifted threshold fails. At .757 with the additional bond, its 5,791 leaves give upper .001069996433 and the lower .0007086599783 at the witness rejects the cap .00060. [Replay](replay.py) · [Output](replay757.log)

[수치만] The [histogram multiplier trial](histogram_tilt.py) compares each broadened partner histogram against the same tagged law, splitting its positive support into thirteen intervals. The multipliers enter the logarithmic generating-function bound before Jensen's relaxation. At .7578 and the trial \(f=.006,r=1.348,T=.082\) this brings the conditional estimator down to .00148187. The pointwise fit is not a global bound. The unweighted generating-function comparator gives about .00287 on a nearby trial. [Multipliers](histogram7578.log) · [Comparator](scout7578.log)

    python -B check.py example7578.json
    python -B replay.py example7578.json

[증명 / 구간산술 인증] One two-gate example reaches \(e=.758\) on the terminal overlap range. Translate the .7578 sextic field profile upward by \(\epsilon=.0004\), taking \(m'=m+\epsilon\), \(e'=e+\epsilon/2\), \(b'=b+\epsilon,\ L'=L+\epsilon\). In the expression relative to \(N(e',1)\), this adds \(.7\epsilon/2\) to the standardized linear coefficient, because \(x'-e'=x-e+\epsilon/2\). The centered law and \(v\) stay fixed. The pre-bond one-body rate gains \(e^2-e'^2\) by the fixed-variance entropy formula. With \(a=-.125739,\ \tau=.99\), the resulting single rate exceeds .0013501953432. Two separate implementations cover \(10^{-5}\le f\le.0024\); Hamming counting covers smaller \(f\). Thus the conditional partner exponent on \(.9952\le |q|\le1\) is bounded by .0013459810. The midpoint verifier uses 2,018 cells and the outward trapezoidal verifier uses 2,020. At \(f=.0024,r=1.4119,T=.0501\), the latter encloses the actual test above .0012026330763, rejecting a claimed .00105 bound. This terminal result leaves lower overlaps to a separate argument. [Profile](example758.json) · [Primary check](example758.log) · [Independent replay](replay758.log)

    python -B check.py example758.json
    python -B replay.py example758.json

[수치만] At the .7578 row, local optimization in the thirteen histogram multipliers and the two conditional-partner parameters gives .00141122 at \(f=.005\) and .00154983 at \(f=.006\). At \(f=.008\) the same stationary branch reaches .00175400. This trial locates the loss of discrimination of this particular histogram test between .006 and .008. It does not establish a sign change for the actual pair exponent. Freezing a rounded thirteen-bin tilt and fugacity reproduces the .005 estimate within \(4\cdot10^{-7}\) at the indicated \(r,T\). [Stationary sweep](sift.py) · [Output](sift7578.log) · [Fixed trial](fixed_hist.py) · [Output](fixed7578.log)

## Complementary degree-six slab

[증명] On \(f\in[.003,.0035]\) use both spins' tagged field histograms. Split \([b,L]\) at \(b+t\) for \(t=.035,.08,.145,.23,.35,.55,.8,1.1,1.5,2,2.7,3.7\). Let \(S_j\) be these thirteen bins, \(p_j=\mu(S_j)\) and let \(\phi(y)\) take the thirteen heights supplied in [the finite test](band_cell.py). In each pair of empirical-law gates, a partner contributes a multiplier \(\exp(\sum_i\phi(Y_i)-nE_\mu\phi)\) whose logarithm per coordinate tends to zero with the gate radius. The row broadening changes each cutoff by a vanishing amount. Each interior jump affects only those original \(Y_i\) within that error of the jump. Impose additional bounded continuous empirical test functions dominating the indicators of small strips around the finitely many jumps; their means tend to zero because \(\mu\) has a density. Their single-state gate costs zero at the tagged law. The same argument accounts for both physical support cutoffs by relaxing them outward before passing to the limits. A positive cutoff on \(f\) ensures continuity of the broadened Gaussian integrals as the cutoff radii vanish.

[증명] At a tagged field value \(x\) let \(Y_s\sim N(M_s(x),D)\). Set
\[
 A(x)=E[e^{\phi(Y_+)}\mathbf1_{[b,L]}(Y_+)],\qquad
 B(x)=E[e^{\phi(Y_-)+Y_--x}\mathbf1_{[b,L]}(Y_-)] .
\]
Use the coefficient generating function on flip sets, a fugacity \(e^\xi\), the flipped-mean multiplier \(\exp(\alpha(x-m+r))\), and the equal-energy identity for the negative-block exponent \(Y_--x\). Applying Jensen separately on each tagged source bin gives the partner upper
\[
 -T^2/2-f\xi-\sum_jp_j\phi_j+
 \sum_j p_j\log\left[\frac{1}{p_j}\int_{S_j}
     (A(x)+e^{\xi+\alpha(x-m+r)} B(x))\,d\mu(x)\right].
\]
The integral of each function of \(Y_s\) is a signed sum of upper-tail Gaussian CDFs at the bin endpoints, with coefficients given by consecutive jumps of \(e^{\phi(y)}\mathbf1_{[b,L]}(y)\). Inside \(B\), completing the square shifts the mean by \(D\) and gives prefactor \(\exp(M_--x+D/2)\). In each parameter box take the smaller of this tested bound and the earlier Jensen upper. The relevant menu uses \(\xi\in\{-.56,-.48\}\) and \(\alpha\in\{0,-1,1,2,-3,4\}\).

[구간산술 인증] On \(.993\le |q|\le.994\) the [primary computation](band7578.log) gives upper .001673760408 on 1,031 boxes, of which 568 use this histogram. Combined with the terminal Hamming and Gaussian comparisons this covers all \(.993\le |q|\le1\). The single rate is greater than .00167852327.

    python -B band_cell.py example7578.json
    python -B band_replay.py example7578.json

[구간산술 인증] The [independently rounded implementation](band_replay.py) additionally cuts its trapezoidal source mesh at all twelve interior boundaries. It uses outward endpoints on each CDF jump, the exponential moment prefactor, every positive sum, and every conditional-bin logarithm. It backs up the primary result with a separate 1,450-box partition and a maximum .001673646341. On 746 of those boxes the partner histogram supplies the certificate. At \(f=.0035,r=1.398,T=.062\) it computes a lower .0009473314119 on the minimum of **both** actual bound functions, so the intentionally shifted cap .00060 fails. [Independent result and control](bandreplay7578.log)

[수치만] An alternative using only the partner field variance and its two signed block energy means gives a candidate stationary value .00164882 at \(f=.0035\), before any global enclosure. The thirteen-bin calculation above supplies the finite certificate. [Trial](block_trial.py) · [Stationary output](block7578.log)

## Translating the .7578 terminal certificate down in energy

[증명 / 구간산술 인증] The degree-six terminal comparison holds uniformly on \(.757\le e'\le .7578,\ .994\le |q|\le1\), with \(\tau=1\). Let \(m=1.5156,\ \epsilon=m-2e'\in[0,.0016]\), and translate each tagged and partner field and their two cutoffs downward by \(\epsilon\). All relative moments and the scalar Rayleigh gate are unchanged. The comparator on \(|q|\ge.994\) uses only the source histogram, the partner's lower row cutoff and its flipped-block energy multiplier. For a shifted coordinate \(x'=x-\epsilon\), the actual mean is related to the base mean by the exact identity
\[
     M'_s(x';T)=M_s(x;T+\epsilon)-\epsilon,\qquad s=\pm1 .
\]
Indeed \(r=m-\operatorname{mean}_{S}(h)\), \(v\), and \(x-m\) are unchanged, so the two contributions involving \(\epsilon\) sum to \(-sq\epsilon-(1-sq)\epsilon=-\epsilon\) once the shift is transferred. Both the positive cutoff probability and the negative tilted Gaussian factor involving \(M_--x\) coincide at the shifted argument. For \(|T+\epsilon|\le .35\) the Gaussian shift penalty increases by \(\epsilon(T+\epsilon)-\epsilon^2/2\le .35\epsilon\). The base comparison covered the entire signed interval, including its negative half. Outside it, \(|T|\ge .35-.0016\) and dropping the partner tests gives the uniform negative upper \(H_2(.003)-(.35-.0016)^2/2<0\). At \(f<10^{-5}\) plain Hamming counting is independent of the translation.

[증명] The translated one-state exponent is \(J(e')=J(.7578)+\epsilon(m+2e')/4\); this follows from translating the entropy at fixed centered law and variance and keeping the same scalar gate. Its increase per unit \(\epsilon\) is at least .7574. The base conditional upper .001649987291 is below the base single floor .00167852327, and .35 is below .7574. Therefore the restricted pair gap stays strict throughout this energy segment on the indicated overlaps. The source and partner row cutoff is always at least .0034. The same shift calculation applies to the optional \([.993,.994]\) histogram if its bins and both support endpoints are translated together. Its larger base upper .001674 also lies below .00167852327. [Directed shift checks and altered-sign tests](translation.log) · [Program](translation.py)

    python -B translation.py

## The calibrated .758 profile and a translation for every short bond

[구간산술 인증] For the [degree-six .758 row](../e758-frame/shape-proof/law.json) with \(a=-.098,\tau=.95853305785124,\ b=.010\), the post-bond one-state rate exceeds .002603888664. The simpler field and flipped-block test suffices for \(.99\le|q|\le1\). Its two independent signed-\(T\) enclosures on \(10^{-5}\le f\le .005\) have 2,066 and 2,068 leaves and respective upper endpoints .002589970582 and .002589903916. The raw Hamming bound suffices for the remaining flips. The same estimator is above .002295707305 at \(f=.005,r=1.373,T=.074\), rejecting a .0014 cap. A wider trial reaching \(f=.006\) hit an undecided cell near \(T=.10025\); this alone gives no lower bound on the true pair exponent. [Inputs](gate758.json) · [Primary proof](gate758.log) · [Independent control](gate-replay758.log) · [Undecided box](wide758.log)

[증명] Here is a translation estimate which also works for \(0<\tau<1\). Lower the depth by \(\epsilon/2\), translate both tagged and partner fields by \(-\epsilon\), and keep \(v,a,\tau\) fixed. In base coordinates the actual translated broadened partner becomes the base Gaussian model after a common shift \(T\mapsto T+\epsilon\) and an extra mean in each independent row
\[
        \delta_i=s_i\,2fr(1-\tau)\epsilon(h_i-m)/v .
\]
This follows by substituting the translated \(h_i,m\) in \(M_{s_i}\) and adding \(\epsilon\) to the resulting partner aligned field. The combined shift of the latent standard Gaussian variables has squared norm per site at most \(\epsilon^2 C_\tau^2\), where
\[
 C_\tau^2=1+(1-\tau)^2/\tau.
\]
Indeed \(T\) has variance \(1/n\), the independent rows have variance \(D\), and \(n^{-1}\sum_i\delta_i^2/D=(1-\tau)^2\epsilon^2\alpha^2/D\) with \(D\ge\tau\alpha^2\). This argument uses the broadened success event before introducing any exponential row multiplier. Physical cutoffs, equal-energy flip-block constraints and translated histogram thresholds coincide in base coordinates.

[증명] Fix an admissible tagged field vector and draw a uniform flip set of size \(nf\). Its \(r\) selects the Gaussian mean shift but not its norm bound. Thus the Radon-Nikodym derivative \(L\) of the corresponding mixture on the joint flip set and Gaussian variables satisfies \(E L^u\le \exp[n u(u-1)\epsilon^2 C_\tau^2/2]\) for \(u>1\). A base success probability \(\exp(-nI)\) becomes at most \(\exp[-n(\sqrt I-\epsilon C_\tau/\sqrt2)_+^2]\), by Hölder and optimization over \(u\). Multiply by the number of flip sets. If the base conditional count at fraction \(f\) had exponential upper \(s_0\ge0\), the translated upper is at most \(s_0+\epsilon C_\tau\sqrt{2 H_2(f)}\). This follows by monotonicity in the original count bound and \(I\ge [H_2(f)-s_0]_+\) in the limit. The case \(H_2(f)\le s_0\) already follows by unrestricted Hamming counting. This uniform estimate also holds after shrinking tagged and partner windows. The microscopic Hamming tail can always be kept separate.

[증명 / 구간산술 인증] At the calibrated .758 profile, \(C_\tau\sqrt{2H_2(.005)}<.252\). The slope of the single-rate increase per unit \(\epsilon\) is at least .7578 over \(.7578\le e'\le .758\). Thus the full \(|q|\ge.99\) terminal certificate holds along this translated segment. Omitting the row shift would give a false equality; both signs fail the explicit test. [Shift and slope checks](bond_translation.py) · [Output](bond-translation.log)

    python -B check.py gate758.json
    python -B replay.py gate758.json
    python -B bond_translation.py

[증명 / 구간산술 인증] The signed Cameron-Martin bound also permits upward translations of the same calibrated .758 profile. On \(.758\le e'\le.75805\) its post-bond single exponent satisfies \(J(e')=J(.758)-e'^2+.758^2>.00252808609\). Two tighter independent covers of \(.99\le |q|\le1\) at the base depth use 3,204 and 3,213 cells. Their conditional count exponents are at most .002499938058 and .002499989886. For the translated partner test, the shift magnitude is at most .0001, so the associated Cameron-Martin loss is less than .00002520. The resulting upper .00252520 is strictly below the single-state exponent on the whole energy segment. This statement concerns only the specified terminal overlaps. [Cells and parameters](gate758-tight.json) · [Primary](gate758-tight.log) · [Independent control](gate-replay758-tight.log) · [Translation comparison](bond-translation.log)

    python -B check.py gate758-tight.json
    python -B replay.py gate758-tight.json
