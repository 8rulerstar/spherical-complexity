# A regular directional law with an energy-dependent spectral band

[증명] For the zero-margin, full-cube hollow Gaussian SK problem set \(m=2e,\ d=2-m\). Use the optimizing variance \(v=v_*\) from the [scalar spectral upper](../spectral/PROOF.md). Its full spectral measure is
\[
 \nu_* = g_*\sigma+p\delta_2,\quad g_*=1/P,\quad
 P(x)=(2-x)(1+r^2-rx)/d,\quad r=m-v/d,\quad p=1-d/(1-r).
\]
Here \(\sigma\) is semicircle measure. At the critical point \(v_c=2-2e_c\). As \(\delta=e-e_c\downarrow0\), \(p/\delta\to L_p=D'(e_c)/v_c^2>0\). The optimization and equality of the scalar entropy cost at this measure are proved in the [spectral disintegration](../directions/PROOF.md), including the identity \(I(\nu_*)=m^2/4+(v-1-\log v)/2+f(v/d-1)\). Let \(C_*=.02946791780433047\ldots\) be the critical fourth coefficient on the mixed-moment ray \((q,2q,4q)\). The earlier row calculation and the independently checked bounds below give \(C_*>0\). [Edge-sharing coefficient](../sharp-edge/FIXED-ENERGY.md)

Define \(\Phi(t)=-\log(1-t^2)\) on \(|t|<1\), with infinite values at its endpoints, and \(\lambda(dy)=\sqrt y\,dy/\pi\) on \(y\ge0\). Let \(w\ge0\) be a bounded probability density with respect to \(\lambda\), supported in \([0,k]\) for a fixed \(k\). It suffices that \(w\) have continuous uniformly bounded nonnegative compactly supported approximations in \(L^2(\lambda)\) on that interval that vanish at its right endpoint. This includes the step profile and continuous shapes considered here. Suppose, for some \(\epsilon>0\) and every measurable \(|u|\le1\),
\[
 \tfrac12\int_0^k \Phi(u)\,d\lambda\ \ge (1+\epsilon) C_*\Big(\int_0^k wu\,d\lambda\Big)^4. \tag{1}
\]
Then the unrestricted local high-probability lower exponent satisfies
\[
 \limsup_{e\downarrow e_c}\frac{U(e)-\underline s(e)}{p^{11/3}}
 \ \le \frac{v_c}{2}\int_0^k y w(y)\,d\lambda(y). \tag{2}
\]
Equality in (1) without strict slack at some nonzero trial is handled by dilating the support by any fixed factor \(a>1\) and replacing \(w(y)\) by \(a^{-3/2}w(y/a)\). Pair entropy gains a factor \(a^{3/2}\), while the cost in (2) gains a factor \(a\). Let \(a\downarrow1\) after the depth limit. This argument also applies to any maximizing sequence of shapes by taking the shapes one at a time. The statement is about the high-probability count with \(n\to\infty\), then shrinking energy windows, followed by \(e\downarrow e_c\).

## Construction and one-spin rate

[증명] Put \(a_p=p^{8/3}\), \(B=[2-ka_p,2]\), \(y=(2-x)/a_p\). Exactly on this band, \(d\sigma=p^4(1-a_p y/4)^{1/2}d\lambda\). Let \(c_b=g_*(2-ka_p)\). Outside \(B\) keep \(g_*\). Inside replace \(g_*\) and the atom by \(c_b+h_p w_p(y)\). Here \(w_p\) is a continuous approximation to \(w\) as described above, chosen to vanish at \(k\), and \(h_p\) makes the mass equal to \(\nu_*(B)\). Since \(r\) tends to \(1-v_c\in(0,1)\), \(P\) is increasing in \(2-x\). Also \(\int_B g_*\,d\sigma=O(\sqrt{a_p})=o(p)\), and \(c_b=O(1/a_p)\). Therefore \(h_p=p^{-3}(1+o(1))>0\) for small \(p\). The intermediate law \(\bar g\sigma\) has the prescribed mass. To restore both raw moments add \(c_1x+c_2(x^2-1)\), where \(c_j=\int x^j(d\nu_*-\bar g\,d\sigma)\). Semicircle orthonormality of \(1,x,x^2-1\) gives exact mass, mean and variance for the resulting \(g\sigma\). Both moment corrections are \(O(p a_p)\), since the two replaced measures have equal mass \(p+O(\sqrt{a_p})\) in an interval of length \(ka_p\). This perturbation preserves positivity: the intermediate density is uniformly bounded away from zero. At each fixed depth the final density is bounded, positive and continuous throughout the compact spectral interval.

[증명] Keeping the same matched row law as the spectral optimum, the single-state loss is exactly
\[
 I(g\sigma)-I(\nu_*)=\tfrac12\int(Pg-1-\log(Pg))\,d\sigma.
\]
Indeed \(P\) is quadratic and \(\int P g\,d\sigma=\int P\,d\nu_*=1\). Outside \(B\) the integrand is uniformly \(O((p a_p)^2)\). Inside, the mass term contributes
\[
 \int_B Pg\,d\sigma=(v_c+o(1)) p a_p\int y w(y)\,d\lambda+o(p a_p),
\]
since \(P(2-a_p y)=(v_c+o(1))a_p y\) uniformly in bounded \(y\). The absolute log term is \(O(p^4(1+|\log p|))=o(pa_p)\): on this band \(Pg\) is at least a uniform positive constant times \(y\) (use the flat baseline \(c_b\)), and at most \(C p^{-3}a_p y\). The singularity of \(\log y\) is integrable. The band normalization term is \(O(p^4)\). This proves the coefficient on the right of (2) for the actual one-state trial. In particular all single rates converge to the same critical rate with vanishing extra tail cost.

## All signed overlap data

[증명] Work with the normalized one-spin Haar change of density and individual weak spectral gates at a typical GOE spectrum from [the counting criterion](../sharp-edge/HAAR.md). At exact marginal gates denote the off-diagonal spectral density by \(u g\), \(|u|\le1\), and write \(W_j=\int x^j u g\,d\sigma\), \(q=W_0\). Set \(B_2=\int u^2\,d\sigma\) and \(z=|q|+|W_1|+|W_2|\). Near zero the pair exponent relative to the product is
\[
 F(q,W_1,W_2)-\tfrac12\int\Phi(u)\,d\sigma,
\quad
 F=H_2((1+q)/2)-\log2-\tfrac12\log(1-q^2)+I_G-I_T .
\]
The seven-constraint [row entropy comparison](../taper-row/PROOF.md) gives a jointly analytic even expansion with identically zero quadratic and \(|F|\le C z^4\), uniformly in marginal parameters on the critical compact. Its homogeneous quartic on the ray \((1,2,4)\) tends to \(C_*\). The use of \(C_*\) requires controlling the *direction* of a possible violating cross measure; taking the unrestricted fourth-derivative norm alone would yield a different numerical constant.

Suppose there is a nonzero local cross measure with nonnegative excess along a sequence of depths approaching criticality. Remote mixed moments and overlaps can be excluded in the joint disorder average by the [raw critical compact and Hamming bounds](../sharp-edge/HAAR.md) and [remote moment coercivity](../taper-row/PROOF.md). To see the quantifiers, at each fixed depth the bounded positive spectral-gate weight restricted to its shrinking neighborhoods can be undone at rate \(\log2-S_g+o(1)\). The initial Gaussian pair and Hamming upper bounds with that factor then retain their strict critical gaps on any fixed annulus of nonzero overlaps once the depth is close enough. For small overlap and mixed moments at fixed distance from zero the raw signed-moment bound is at most \(-c(W_1^2+w_2^2)+Cq^2+o(1)\) relative to product, where \(w_2=W_2-2mW_1+m^2q\), and the additional one-state costs tend to zero. Thus any sequence not already excluded by those raw tests has \(q\to0,\ z\to0\). These remote estimates are used only after averaging the disorder. In the local calculation the eigenvalues are fixed.

[증명] A nonnegative local excess forces \(B_2\le2Cz^4\) since \(\Phi(u)\ge u^2\). Uniformly along the chosen family, \(\|(2-x)g\|_{L^2(\sigma)}\le C\): the regular part has a bounded product with \(2-x\); the band's bounded bump contributes \(O(a_p p^{-3}p^2)=O(p^{5/3})\) in this norm. By Cauchy-Schwarz,
\[
 W_1-2q=O(\sqrt{B_2}),\qquad W_2-4q=O(\sqrt{B_2}).
\]
Hence \(z\le 7|q|+O(z^2)\). If \(q=0\) then \(z=B_2=0\). Otherwise \(z=O(|q|)\), \(W_j=2^j q+O(q^2)\), and the analytic expansion gives \(F=(C_*+o(1))q^4\) even if the trial cross density has both signs.

Outside \(B\) the density is bounded by \(C/(2-x)\) uniformly. Splitting \(2-x\le t\) from the complement shows \(\int_{B^c}|u|g\,d\sigma\le C(\sqrt t+t^{-1/4}\sqrt{B_2})\). Choose \(t=B_2^{2/3}\) when \(B_2>0\). This bounds the outside contribution by \(O(B_2^{1/3})=o(|q|)\). The band mass is \(p(1+o(1))\), so \(|q|/p\le1+o(1)\). Moreover \(\int_B g^2d\sigma=O(p^{-2})\). Cauchy-Schwarz for the inside signed mass implies \(B_2\ge c q^2p^2\). This contradicts \(B_2=O(q^4)\) on any sequence \(|q|/p\to0\). On the remaining subsequences \(|q|/p\) is bounded below. Regard the restriction of \(u\) to the shrinking band as a function of \(y\). Uniformly over \(|u|\le1\),
\[
 q/p=\int_0^k w u\,d\lambda+o(1).
\]
Indeed the flat regular mass and the outside contribution divided by \(p\) tend to zero here; boundedness of \(u\) makes the \(L^1\) error in the band density harmless. The spectral log cost on \(B\) is at least \((1-o(1))p^4\int\Phi(u)d\lambda/2\) by the exact semicircle change of variables and positivity, also for unbounded log costs. Applying (1) gives a strict contradiction with \(F=(C_*+o(1))q^4\). This covers all possible ratios of \(|q|/p\) and proves strict exclusion for the local, non-product overlap data for sufficiently small \(p\).

[증명] At fixed depth select the small ball in the Haar criterion using its fixed positive and bounded density \(g\). The five-statistic covariance and Fourier density estimate depend on this depth and remain finite. Compactness then upgrades the strict complementary bounds to fixed weak gates, and the row prefactor is uniform for the separate marginal moments in those gates. Alternatively, on the exponential scale one may shrink the gates sufficiently slowly and use [positive-margin amplification and repair](../deep-center/AMPLIFICATION.md). To use positive margin, retune the row law on \([b,\infty)\) to the same \(m,v\) for arbitrarily small positive \(b\); the moment Hessian is nonsingular and the central quartic and all bounds above are continuous there. If strict exclusion failed arbitrarily close to criticality with arbitrarily small margins one could select a countersequence with \(b\to0\), already excluded. At each fixed sufficiently small depth one can thus take positive margins tending to zero; the one-spin entropy tends to its zero-margin value. Constants for the local central limit estimate, gate widths and initial margin need only exist at that fixed depth. The criterion gives Paley-Zygmund seeds for the same weighted count, then the unrestricted hollow-model count at target margin zero. This proves (2).

## A flat profile and a diagnostic converse

[증명] Take \(w=1/\lambda([0,K])\) on \([0,K]\). A linear rim of length tending to zero in the scaled variable provides the continuous approximants above. Jensen gives \(\int\Phi(u)\,d\lambda\ge[2K^{3/2}/(3\pi)]\Phi(\int wu\,d\lambda)\), with equality for constant band fractions. Consequently (1) holds as soon as
\[
 K>K_f=\left(3\pi C_*\max_{0<t<1}\frac{t^4}{-\log(1-t^2)}\right)^{2/3}.
\]
The maximum is at \(t^2=y\) with \(y=2(1-y)(-\log(1-y))\). With \(z=-\log(1-y)>0\), the equation becomes \(e^z=1+2z\), which has a unique positive root by strict convexity. The mean scaled distance under this profile is \(3K/5\). Letting \(K\downarrow K_f\) gives the right side \(3v_cK_f/10\) in (2). A tapered profile can further improve this constant.

[증명] There is a contrasting obstruction at the same power for the procedure that requires a product pair exponent for the individually prescribed spectral law and matched truncated row. Let \(p=p_*(e)\) denote the optimal upper-edge mass. Consider any sequence of regular individual directional laws with total one-state loss \(A=U-S_g\) and a subexponential raw second-moment ratio for these gates in the shrinking-window, typical-spectrum sense. Then
\[
 \liminf_{e\downarrow e_c}\frac{A}{p^{11/3}}
 \ \ge\ \frac{v_c K_f}{2}(1-\beta)\beta^{8/3},\qquad \beta=8/11. \tag{3}
\]
This inequality concerns the method with these marginal gates. It places no such lower bound on the actual loss \(U-\overline s\).

For a subsequence violating (3), \(A=O(p^{11/3})=o(D^3)\). The scalar supporting-line localization in [the fourth-order upper](../edge-coordinate/QUARTIC.md) gives \(v-v_*=o(D)\): for each fixed \(\eta>0\) the convex supporting-line gap outside \(|v-v_*|\le\eta D\) costs \(c_\eta D^3\) on the uncapped branch, and the capped branch has a positive cost. Thus the fixed-variance optimal atom \(p_v/p\to1\). The spectral excess at that variance obeys \(D(\sigma\Vert P_v\nu)\le2A\), and \(\mu=P_v\nu\) is a probability because \(P_v\) is quadratic. Fix \(K>0\), set \(b=Kp^{8/3}\), and denote the actual mass on \(B=[2-b,2]\) by \(p_B\). Use the test \(1-\theta F\), \(F=\mathbf1_{B^c}/P_v\), \(\theta=\gamma v_c b\), \(0<\gamma<1\), in the entropy variational bound with numerator \(\sigma\). The product \(\theta F\) stays bounded below 1, since the minimum of \(P_v\) on the complement is \((v_c+o(1))b\). The inequality \(-\log(1-a)\ge a\) for the denominator, a quadratic Taylor lower for the numerator log, and \(\int F^2d\sigma=O(b^{-1/2})\) show
\[
 2A\ge\theta\big(E_\mu F-E_\sigma F\big)-O_\gamma(\theta^2 b^{-1/2}).
\]
Here \(E_\mu F=1-p_B\), while \(E_\sigma F=1-p_v-O(\sqrt b)\). In particular \(p_B\ge p_v-2A/(\gamma v_c b)-O_\gamma(\sqrt b)\). For a subsequence with limiting normalized loss strictly below the right side of (3), choose \(K<K_f\beta^{8/3}\) sufficiently close to that upper endpoint, and then \(\gamma<1\) sufficiently close to 1. This ensures \(p_B\ge\beta p\) eventually.

Now prescribe mixed spectral measure \((q/p_B)\nu|_B\) with \(q=t\beta p\), where \(t\) is the maximizer in \(K_f\). This is positive in both sum/difference channels because \(t<1\). Its mixed moments satisfy \(W_j/q=2^j+O(b)\). The near-edge finite-dimensional row saddle therefore gives \(F=(C_*+o(1))t^4\beta^4p^4\). The negative spectral term has magnitude at most \(\sigma(B)\Phi(t)/2=(K^{3/2}/(3\pi)+o(1))p^4\Phi(t)\). The former is strictly greater by the choice of \(K\). At each fixed depth the open-bin Wishart lower and the local tilted-row density lower realize these same marginals for the joint count: use the code-independent [edge-sharing construction](../sharp-edge/FIXED-ENERGY.md). Gates that additionally pin both full truncated marginals admit the [full-marginal coupling](../../../F/optimizer/PROOF.md) with its logarithmically increasing clipping as \(q\to0\); one may take finite positive-margin and upper truncation approximations after fixing depth and overlap. Thus the exhibited trial contradicts the hypothesized product second moment. Maximizing \((1-\beta)\beta^{8/3}\) gives \(\beta=8/11\). This proves (3) in the indicated class.

[구간산술 인증] \(K_f\) lies in \((.23388264761570,.23388264761571)\). The flat-profile coefficient in (2) is below .046009444600118 in units \(p^{11/3}\), and below 50.34080139577 in units \((e-e_c)^{11/3}\). The method threshold in (3) is above .00894575736794 and 9.78791634866, respectively. At its unique worst constant band fraction the real test accepts width .24 and rejects .23. [Directed critical-moment recurrence and band test](constants.py) · [Output](constants.log)

[증명] In particular the true exponents, whether or not they coincide at a given fixed depth, satisfy
\[
 \Sigma(e)-\underline s(e)=\frac{D'(e_c)^3}{6v_c^3}(e-e_c)^3+O((e-e_c)^{11/3}),\qquad
 \Sigma(e)-\overline s(e)=\frac{D'(e_c)^3}{6v_c^3}(e-e_c)^3+O((e-e_c)^{11/3}).
\]
Indeed the scalar upper has the stated cubic deficit with an \(O((e-e_c)^4)\) remainder by its analytic saddle near the boundary. The [existing quartic upper improvement](../edge-coordinate/QUARTIC.md) remains compatible with these estimates. The constants in the limsup of (2) do not specify a numerical right-hand radius for applying any larger remainder constant.

[수치만] An independent check uses direct half-line integrals to determine the critical row and a two-dimensional physical-coordinate quadrature for the row cumulants. Minimizing over the band-sharing fraction numerically reproduces the flat coefficient. A separate 54-decimal eigenvalue-angle quadrature uses a continuous linear rim, restores both raw moments, and recovers the normalized one-state costs .0427922471, .0449149520 and .0458406262 at edge masses \(10^{-3},10^{-5},10^{-8}\), approaching .0460094446. The latter quadrature fixes the critical mean and varies the variance to obtain the prescribed mass; formula (2) has the same limiting coefficient along this path. These finite tests concern the spectral cost. [Independent implementation](independent.py) · [Log](independent.log)

Run each calculation in this directory with assertions enabled.

~~~sh
python -B constants.py
python -B independent.py
~~~
