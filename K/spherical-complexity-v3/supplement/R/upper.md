# Two bulk gradients in a common disorder event

**[증명] [구간산술 인증]** For the local all-index count in the spherical model with covariance \(.7q^2+.3q^6\), let \(S_+\) be its upper in-probability exponent, with volume sent to infinity before the energy window shrinks. Write \(U\) for the fixed-spectrum upper in O, \(b=.3,\ g=\sqrt{.35},\ \beta=7/9,\ s=9/16\). The following decrements can be subtracted from \(U\). The scalar and gradient tests refer to a single mixed disorder sample.

| Energy | Number of nested scalar cuts | Certified decrement | Certified \(S_+\) upper, rounded up | Upper minus continuous KDK, numerical |
|---:|---:|---:|---:|---:|
| 1.60 | 23 | \(1.86750\,10^{-8}\) | 0.060835709548552 | \(1.1510\,10^{-8}\) |
| 1.63 | 22 | \(4.70364\,10^{-7}\) | 0.040636414769867 | \(5.0081\,10^{-7}\) |
| 1.66 | 19 | \(3.42253\,10^{-6}\) | 0.019830452773273 | \(5.4369\,10^{-6}\) |

**[증명] [구간산술 인증]** The observable gain at the precision in the table comes from a revised localization of the Rayleigh mark, more scalar multipliers, and a sharper entropy integral. In addition, the two bulk gradient gates contribute at least \(10^{-54}\) beyond each *unrounded scalar dual cell minorant* constructed below. This increment is a lower bound on the cost forced by the combined proof. It does not supply a comparison to the best possible upper obtainable with scalar tests. **[수치만]** The continuous KDK values used in the last column come from O's comparison.csv continuous-branch computation. A rigorous bound on their discretization error is unavailable.

## Scalar dual with its remainder retained

**[증명]** Condition on typical quadratic GOE \(M\), for which ordered eigenvalues converge uniformly to semicircle quantiles including the edges. With \(\rho\) the semicircle law, a root direction has spectral law \(\nu\), mark \(a=\int x\,d\nu\), and \(u\) is its unit vector. Write \(y=2-x\), \(d=2-a,\ k=\beta d,\ q=(1-k)^2/d,\ Q(y)=y(q+\beta y)\) and \(\alpha=1-d/(1-k)\). In the indicated neighborhoods the maximizing angular law at fixed \(a\) has density \(1/Q\) and mass \(\alpha\) at the upper edge. O's fixed-spectrum Kac–Rice upper gives the loss \(L\) from this optimal direction at the same \(a\) (O/strict.md §1). The scalar objective has curvature bounded above by \(-c_a\) with \(c_a=1/2+g^2/b-(4g)^2/(2\cdot 10.4)>1\). Its unique maximizing mark is \(a_*\). Split \([a_*-.004,a_*+.004]\) into 2000 closed intervals. Outside, curvature gives \(c_a(.004)^2/2\). In each cell \([a_l,a_h]\) use \(R=E+g(a_l-4)>0\) and \(q_l=q(a_l),q_h=q(a_h)\).

**[증명]** The independent pure field \(X\) in unit-vector normalization has covariance \(b(z\cdot z')^6/N\). For widths \(\ell_i\) in increasing order the top spaces \(V_i\) consist of eigenvalues \(x\ge2-\ell_i\); outliers, if any, are included. Let \(m_i=\|P_{V_i}u\|^2\), \(z_i=P_{V_i}u/\sqrt{m_i}\) when \(m_i>0\). If a mass is zero, choose any unit vector in the corresponding subspace. Put \(t=\sum\theta_i\) and use the positive multipliers in upper_trials.csv. Q/upper.md and Q/pure_cap.md prove that, with probability tending to one, simultaneously \(\sup_{z\in V_i,\|z\|=1}X(z)\le\tau_i+o(1)\), with \(\tau_i=1.958666\sqrt{2b/(3\pi)}\ell_i^{3/4}\) (equivalently use a fixed positive slack and send it to zero). At fixed root and root jet, the mean of \(X(z_i)\) is at least \(R m_i^3+o(1)\); \(N\operatorname{Var}(\sum\theta_i X(z_i))\le bt^2\). Shift the conditional Gaussian by the exponential tilt \(\exp(-N\sum\theta_i X(z_i))\), normalized to mean one, calling the resulting measure \(\widetilde P\). For any further mark \(G\), the conditional probability of all scalar caps at the probes and \(G\) is at most
\[
 \exp\{-N[\sum_i\theta_i(Rm_i^3-\tau_i)-bt^2/2-o(1)]\}\,\widetilde P(G).
\]
Mean/covariance bounds hold for fixed finite spectral cells. The common cutoff event implies each tested probe bound.

**[증명]** Minorize \(m_i^3\ge 3m^2m_i-2m^3\) at the listed anchor \(m\). Put \(D=6Rm^2t\), \(\lambda(y)=6Rm^2\sum_{i:\,\ell_i<y}\theta_i\) and \(H=Q-\lambda\). For \(f=d\nu_{ac}/d\rho\), the loss identity is
\[
 2L+6Rm^2\sum_i\theta_i m_i
 =D+\int\log(1-\lambda/Q)\,d\rho+2L',\qquad
 2L'=\int H\,d\nu-1-\int\log(Hf)\,d\rho .
\]
In particular \(L'\ge0\). It consists of the integral of \(Hf-1-\log(Hf)\) and the singular contribution \(\int H\,d\nu_s\), each divided by two. Formulae include singular endpoint mass. Use tagged copies of spectral cuts as in O/strict.md; at a cut use the \(H\) of that side, and the associated tested mass. The density of \(\rho\) at a point is nonatomic.

**[증명]** To bound the integral in closed form write \(\Lambda_i=6Rm^2\sum_{j\le i}\theta_j,\ r_i=\Lambda_i/(q_l\ell_i)\), \(\ell_{k+1}=4\). The linear part satisfies
\[
 \int\lambda/Q\,d\rho\le6Rm^2\sum_i\theta_i(1-\alpha(a_l)-\sigma_i),\quad
 \sigma_i=\frac{\sqrt{\ell_i(4-\ell_i)}}{\pi(q_h+\beta\ell_i)} .
\]
For the remaining part replace \(Q\ge q_l y,\ d\rho\le\sqrt y\,dy/\pi\) on the shell. Integrate the powers \(j=2,\ldots,12\) and dominate the rest by the thirteenth term times \((1-r_i)^{-1}\). The resulting positive upper bound for the integrated remainder is
\[
 H_{\rm rem}=\sum_{i}\sum_{j=2}^{13}
 \frac{r_i^j\ell_i^{3/2}[1-(\ell_i/\ell_{i+1})^{j-3/2}]}
 {\pi j(j-3/2)}\,c_{ij},\qquad
 c_{ij}=\begin{cases}1&j<13,\\(1-r_i)^{-1}&j=13.\end{cases}
\]
Denote the scalar minorant by
\[
 B_{\rm cell}=c_a\,\operatorname{dist}(a_*,[a_l,a_h])^2/2+
 \sum_i\theta_i[3Rm^2(\alpha(a_l)+\sigma_i)-2Rm^3-\tau_i]-bt^2/2-H_{\rm rem}/2.
\]
At each profile in the cell the full loss is bounded below by \(B_{\rm cell}+L'\) plus the negative normalized log of the further gate under \(\widetilde P\). For large \(L'\) this already gives the required improvement.

## All-direction gradient gates

**[증명]** Use the ultrathin band \(V_0=\{y<\eta\}\), \(\eta=10^{-30}\), and the two disjoint fixed bulk intervals in the \(x\)-coordinate \(I_1=[-1.8,-1.5], I_2=[-.3,0]\). Fix \(h=.01\) and \(\epsilon=10^{-54}\). The directed scalar-cell checks give
\[
 H(y)\ge h y,\quad H\le24,\quad H|_{I_j}>4,\quad
 1-\int\rho/H>.045 .
\]
For the mass bound use \(1-\int\rho/Q=\alpha(a)\) and integrate \(1/H-1/Q\le\Lambda_i/[(1-r_i)q_l^2y^2]\) over each shell. For \(L'<\epsilon\) take \(s_0=h\eta/2\). Applying the entropy inequality to \(H-s_0{\bf1}_{y\ge\eta}\) bounds the exterior mass:
\[
 \nu(y\ge\eta)\le
 \frac{2\epsilon}{s_0}+\int_{y\ge\eta}\frac{-\log(1-s_0/H)}{s_0}\,d\rho
 \le\frac{2\epsilon}{s_0}+\int\rho/H+\frac{2s_0}{\pi h^2\sqrt\eta}.
\]
Here \(-\log(1-z)\le z+z^2\) on \([0,1/2]\). Thus \(r^2:=\|P_{V_0}u\|^2>.03\). This is uniform on all competitive profiles, including profiles whose singular mass was initially placed on different eigenvectors. It allows testing the direction \(z=P_{V_0}u/r\). Also
\[
 \|H\nu-\rho\|_{\rm TV,full}\le(\sqrt{24}+1)\sqrt{2\epsilon}+2\epsilon .
\]
Use \((\sqrt w-1)^2\le w-1-\log w\), Cauchy–Schwarz on \(Hf-1\), and the separate singular term in \(2L'\).

**[증명]** In the common disorder event require, *for every* unit \(z\in V_0\) and both \(I\),
\[
 \big|\|P_I\nabla X(z)\|^2-6b\rho(I)\big|\le10^{-14}.
\]
Its unconditional probability tends to one on typical GOE samples. For fixed \(z\) this squared norm has the law \((6b/N)\chi^2_{\operatorname{rank}P_I}\). The chi-square moment generating function gives a tail exponent at least \((10^{-14})^2/1000\) for half the displayed width, for large \(N\). For example \(\Pr(|\chi_n^2-n|\ge N v)\le 2\exp[-Nv^2/8]\) if \(n\le N,0<v<1/2\), by the two one-sided exponential tilts. Leave fixed slack for converging rank fractions. A mesh of radius \(10^{-22}\) in \(V_0\) has normalized log size at most \(\rho(V_0)\log(3\,10^{22})+o(1)<10^{-42}+o(1)\). Uniformly the symmetric Gaussian six-linear tensor operator norm is at most 50 with probability tending to one: at a six-tuple of unit vectors the contraction is centered Gaussian of variance at most \(b/N\); a product of six \(1/12\)-nets of full spheres has size at most \(25^{6N}\). On this mesh, absolute values exceeding 25 have exponentially small union probability. Telescoping the six arguments increases the bound by the factor \((1-6/12)^{-1}\). Thus \(\|\nabla X\|\le300,\ \|\nabla^2 X\|\le1500\) on the unit ball, and each squared norm is \(9\,10^5\)-Lipschitz. Interpolation between mesh points fits the remaining slack. The order of limits permits the exceptionally small *fixed* band width.

## Conditional cost of the gates

**[증명]** The prescribed pure ambient root gradient is \(T=6(E-ga)u-2g(M-aI)u\). It includes the root value by Euler's identity. Its unconditioned covariance is \(6b(I+5uu^\top)/N\); the cross block from the probe gradient to the root gradient is \(6b(r^5I+5r^4uz^\top)/N\). After conditioning on this root jet and tilting by the scalar probes, the conditional bulk-gradient mean has form
\[
 \mathbb E_{\widetilde P} P_I\nabla X(z)=r^5P_I(CI-2gM)u
\]
with the *same* real \(C\) for both intervals. Indeed the raw gradient-to-scalar covariance at each top-band probe vanishes upon bulk projection. In the remaining root regression the tilt replaces \(T\) by \(T+6b\sum_i\theta_i (z_i\cdot u)^5z_i\); its correction after multiplying by \((I+5uu^\top)^{-1}\) projects into \(\mathrm{span}(P_Iu)\). In finite volumes \(\|M\|\le2+o(1)\), \(t<.01\), and the corrected \(T\) has norm at most 23 for large \(N\). The inverse has operator norm one. Its coefficient along \(P_Iu\) before the term \(5z^\top(\cdot)/r\) is bounded in absolute value by \(6(|E|+2g)+4g+5\cdot23/6<40\). Consequently \(|C|\le40+5\cdot23/\sqrt{.03}<1500\) and the mean norm is at most \(6\cdot23<150\). Finite volume marks in shrinking energy windows can use these same strict bounds.

**[증명]** The bulk gradient covariance has operator norm at most \(6b/N\); on the codimension-at-most-one space in \(I\) perpendicular to \(P_Iu\) it is \(6b(1-r^{10})I/N\). The tilt leaves it unchanged. Thus the conditional expected squared norm minus its unconditioned target equals
\[
 r^{10}\left[\int_I(C-2gx)^2\,d\nu-6b\rho(I)\right]+o(1).
\]
In brackets one can replace \(d\nu\) by \(d\rho/H\) with error at most \(1503^2\|H\nu-\rho\|_{\rm TV,full}/4<10^{-18}\).

**[증명] [구간산술 인증]** On both bulk windows \(H=\beta(2-x)(\zeta-x)-D\), \(\zeta=k+1/k\in(2.8,3.2)\), \(0<D<.01\). Since \(4g^2=6b\beta\), the residual numerator
\[
 P(x)=(C-2gx)^2-6bH(x)
 = C^2-8g^2\zeta+6bD+[4g^2(2+\zeta)-4gC]x
\]
is affine. Assume both \(|\int_{I_j}P\,d\rho/H|\le 10^{-5}\). Each weight is at least \(.3\sqrt{4-1.8^2}/(34\pi)>.002\), by \(H\le17\) on the intervals. The two weighted centroids are separated by at least 1.2. It follows that the absolute slope is at most \(2\,10^{-5}/(1.2\cdot .002)\). Write \(C_*=g(2+\zeta)\); then \(|C-C_*|\le|P'|/(4g)\), and \(|P(0)|\le10^{-5}/.002+.3|P'|\). But \(P(0)=g^2(\zeta-2)^2+6bD+(C-C_*)(C+C_*)>.17\), a contradiction. Thus one conditional squared norm misses its common environment target by more than \((.03)^5(10^{-5}-10^{-18})>2\,10^{-13}\), asymptotically.

**[증명]** The expected probe norm and its root mean square differ by \(o(1)\) uniformly by Gaussian Poincaré and the bound on its covariance operator. The root mean square is below 151 and the common target norm is below 2. A deviation of the squared norm by the amount just found requires a deviation of the norm from its tilted expectation of at least \(4\,10^{-16}\) on the common good event, for large volume. Indeed convert the squared separation using the sum of the target and conditional norm scales (bounded here by 310) and retain slack for the event width and rank error. Gaussian Lipschitz concentration for that single norm gives an exponential cost of at least \((4\,10^{-16})^2/(12b)>10^{-54}\). The violating bin may vary with the root profile. Both bins belong to the common event, so no adaptive choice of disorder is involved. There is no independence assumption between the two squared norms or their scalar probes.

**[증명]** Combining these estimates gives loss at least \(B_{\rm cell}+10^{-54}\) both for \(L'\ge10^{-54}\) and for \(L'<10^{-54}\). For the limiting argument adjoin all closed spectral sides of \(V_i,V_0,I_1,I_2\) to the tagged compactification in O/strict.md. Along a subsequence all tested masses and first/second restricted moments converge; a scalar with bounded \(C\) has a convergent subsequence. Each finite-rank defect in the covariance trace vanishes after normalization. Dirichlet coarse-graining gives the lower semicontinuous profile cost; the mark loss and added limiting Gaussian bound just derived apply to every limiting profile, yielding the closed upper through compactness. Multiply the count by the indicator of the common scalar and gradient event. The clipped Kac–Rice determinant outside its uniform superexponential tail is bounded pointwise; inside that tail use its second moment as in O/strict.md §1. No independence of this determinant from the extra marks is required. Markov's inequality and the vanishing probability of the complementary disorder give the upper for the typical count. The displayed exponents are positive, hence regularization by \(\log(1+Z)\) allows the same upper.

## Reproduction and scope

**[구간산술 인증]** Run `python -B upper_cert.py` with python-flint. It bisects the optimizing mark with directed balls, verifies the scalar cell, mass, gradient and net inequalities, and checks the double-root degeneration \(\zeta=2,D=0,C=4g\), where both coefficients of \(P\) vanish. An independent verification of the three scalar decrements uses `python -B upper_independent.py` with interval mpmath. It differentiates the original marked objective, aggregates the series by powers across all shells, and uses adaptive mark enclosures. It rejects the proposed stronger scalar minorants \(1.869\,10^{-8},4.72\,10^{-7},3.45\,10^{-6}\) by evaluating at \(a_*\). A direct Gaussian block inversion with five nested scalar probes also checks the bulk drift and transverse covariance. Replacing the coefficient of the Rayleigh coordinate from \(2g\) to \(1.99g\) breaks its common-intercept test on four explicit coordinates. These controls test the specific sufficient inequalities. Raw parameters are in upper_trials.csv. **[수치만]** upper_design.py records the exploratory constrained search; the certificates consume the frozen decimals independently of that search. These finite-dimensional estimates leave a positive numerical distance between the proven endpoints and the continuous KDK values.
