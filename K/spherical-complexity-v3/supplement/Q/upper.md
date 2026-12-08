# Common pure-field tests on nested GOE bands

**[증명]** In the spherical \(0.7q^2+0.3q^6\) model let \(U(E)\) be the all-index upper in [O](../../sections/spectral.tex), \(b=.3,\ g=\sqrt{.35},\ s=9/16,\ \beta=7/9\). In increasing order of width let \(B_j=[2-\ell_j,2]\), \(j=1,\dots,k\). Condition the upper count on the intersection of \(k\) sample-wide events for the **same** pure-six field. This gives \(k\) simultaneous constraints in a single first-moment calculation. They are not independent and their costs must not be added.

## A one-sided field envelope

**[증명] [구간산술 인증]** At fixed typical quadratic GOE let \(r_j\) be the rank of band \(j\), absorbing edge outliers. With \(X\) the normalized pure field, its restriction to that band is in law \(\sqrt{br_j/N}\) times the pure-six field on unit directions in dimension \(r_j\) with covariance \((v\cdot w)^6/r_j\). At every fixed positive width \(r_j\to\infty\); the maximum converges in probability after this rescaling to the pure-six ground depth \(P_6\). The even pure model has \(1.9586659989<P_6<1.958666\). See [Q's pure-ground theorem and certificate](pure_cap.md). Since \(\rho(B_j)\le2\ell_j^{3/2}/(3\pi)\), for each fixed tolerance \(\epsilon>0\) and finite list of bands the event
\[
 \sup_{z\in B_j,\ \|z\|=1} X(z)\le\tau_j+\epsilon,\qquad
 \tau_j=1.958666\sqrt{2b/(3\pi)}\,\ell_j^{3/4},\qquad 1\le j\le k
\]
has probability tending to one. Membership means membership of the spectral subspace; a finite union bound handles all bands simultaneously.

**[증명]** Fix a one-point profile \(\nu\) of mean \(a\) and unit direction \(u\); put \(m_j=\|P_j u\|^2\), \(z_j=P_j u/\sqrt{m_j}\) and \(x_j=z_j^\top Mz_j\) for \(m_j>0\). For zero mass select an arbitrary unit direction in the band, which is perpendicular to \(u\) and has zero conditional mean. Conditional on the value and vanishing gradient of the mixed field, [O's jet regression](../../sections/sixth-upper.tex) gives mean \(\mu_j=m_j^3(E+ga-2g x_j)\), and \(N\,\operatorname{Var}(X(z_j))\le b\). The vector is jointly Gaussian. Before jet regression its \(ij\) entry, multiplied by \(N\), is \(b(\min(m_i,m_j)/\max(m_i,m_j))^3\) when both masses are positive. After regression its covariance in every linear combination only decreases. With nonnegative \(\theta_j=t w_j,\ \sum w_j=1\), its variance multiplied by \(N\) is consequently at most \(bt^2\). Gaussian exponential Markov gives the following lower bound on the extra rate cost of the common event,
\[
 T_{\rm field}\ \ge\ 
 t\sum_j w_j(Rm_j^3-\tau_j)-bt^2/2,\qquad R\le E+ga-4g.
 \tag{1}
\]
Finite-\(N\) edge discrepancies and the common tolerance disappear after taking volume, shrinking energy windows, and sending tolerance to zero. The clipped-determinant exceptional event and the disorder mark in first-order Kac–Rice are treated as in [O §1](../../sections/sixth-upper.tex). O's uniform superexponential determinant tail permits the Gaussian probability exponent in full. Apply Markov to the count times the common-event indicator and add the vanishing probability of the complement.

## One joint angular dual

**[증명]** With \(a_c=2-s<a<2\), put \(d=2-a,\ k_0=\beta d,\ Q(y)=y(q(a)+\beta y)\), \(q(a)=(1-k_0)^2/d,\ y=2-x,\ \alpha(a)=1-d/(1-k_0)\). For profiles of mean \(a\) the loss relative to the optimal angular density has the exact expression
\[
 2L=\int Q\,d\nu-1-\int\log(Qf)\,d\rho,\qquad
 f=d\nu_{\rm ac}/d\rho.
\]
The optimizing profile has density \(1/Q\) and an atom \(\alpha(a)\) at \(x=2\). The scalar objective after taking that angular optimum is \(F_E(a)-K(a)\) in O.

**[증명]** Localize \(a\) to \([a_*-r_a,a_*+r_a]\), with \(a_*\) the unique optimizer. Outside it the scalar loss is at least \(c_a r_a^2/2\), where \(c_a=.5+g^2/b-(4g)^2/(2B)\), \(B=10.4\), by strong concavity in O. Both \(q(a),\alpha(a)\) are increasing here; their derivatives have this sign since \(0<\beta d<1\). Set \(q_0=q(a_*-r_a)\), \(q_1=q(a_*+r_a)\), \(\alpha_0=\alpha(a_*-r_a)\), \(R=E+g(a_*-r_a)-4g>0\). Choose any \(m_0>0\). Tangency gives \(m_j^3\ge3m_0^2m_j-2m_0^3\). Write \(D=6tRm_0^2\) and \(\lambda(y)=D\sum_{j:\,y>\ell_j}w_j\). If \(\lambda(y)<Q(y)\) for \(y>0\), positivity of \(z-1-\log z\) yields
\[
 2L+D\sum_j w_jm_j\ \ge\
 D+\int\log(1-\lambda(y)/Q(y))\,d\rho .
 \tag{2}
\]
Indeed subtracting the right from the left leaves the entropy of \((Q-\lambda)f\) plus the nonnegative singular contribution \(\int(Q-\lambda)d\nu_{\rm sing}\); the vanishing endpoint has zero semicircle mass. This step handles competing placements of the top mass across all cuts at once.

**[증명]** Put \(\Lambda_i=D\sum_{j\le i}w_j,\ \ell_{k+1}=4\) and \(r_i=\Lambda_i/(q_0\ell_i)<1\). The inverse density inside band \(i\) integrates to at least
\[
 \sigma_i=\frac{\sqrt{4-\ell_i}\sqrt{\ell_i}}{\pi(q_1+\beta\ell_i)}
\]
because \(\rho(dy)=\sqrt{y(4-y)}\,dy/(2\pi)\). Thus \(\int\lambda/Q\,d\rho\le D(1-\alpha_0-\sum w_i\sigma_i)\). Using \(-\log(1-z)-z\le z^2/2+z^3/(3(1-r_i))\) on the \(i\)-th shell and \(\rho(dy)\le\sqrt y\,dy/\pi\), the integrated remainder is bounded by
\[
 H=\sum_i \frac{\Lambda_i^2}{\pi q_0^2}
       (\ell_i^{-1/2}-\ell_{i+1}^{-1/2})+\sum_i\frac{2\Lambda_i^3}{9\pi q_0^3(1-r_i)}(\ell_i^{-3/2}-\ell_{i+1}^{-3/2}).
\]
Equations (1) and (2) therefore give a uniform loss from \(U\) inside the scalar neighborhood of at least
\[
 L_{\rm in}=t\{3Rm_0^2(\alpha_0+\sum w_i\sigma_i)-2Rm_0^3-\sum w_i\tau_i\}
                         -bt^2/2-H/2.
\]
The decrement that can be used is \(\min(L_{\rm in},c_a r_a^2/2)\). The proof only uses the conditional covariance upper in the specific chosen linear functional; it does not assume different bands have independent gradients or field values.

**[구간산술 인증]** All inputs are finite decimals in [upper_inputs.csv](../../checks/Q/upper_inputs.csv). The directed computation [upper_cert.py](../../checks/Q/upper_cert.py) encloses the scalar optimizer by bisection and checks all shell inequalities. At each energy the four-band certificate retains all three cut widths of the three-band certificate and adds one more; the nonnegative dual weights may be readjusted. The entries below are rounded downward. Subtract each from the original \(U\).

| Energy | Three bands | Four bands |
|---:|---:|---:|
| 1.60 | \(1.675\,10^{-8}\) | \(1.690\,10^{-8}\) |
| 1.63 | \(3.881\,10^{-7}\) | \(3.945\,10^{-7}\) |
| 1.66 | \(2.611\,10^{-6}\) | \(2.673\,10^{-6}\) |

**[구간산술 인증]** At \(E=1.63,\ k=4\), substituting the same parameters into the computed inside loss gives \(3.94553320099\ldots\,10^{-7}\), so the strengthened bound \(3.950\,10^{-7}\) on that sufficient expression fails. The program computes analogous controls at the other five inputs. **[수치만]** Independent quadrature of the logarithmic angular dual and solution of the original scalar optimization are provided in [upper_independent.py](../../checks/Q/upper_independent.py).

## A ceiling on this relaxation even as the number of bands grows

**[증명]** There is a quantitative obstruction to recovering the indicated replica values by (1) alone. At the angular optimizer put \(\alpha=\alpha(a_*),\ q_*=q(a_*),\ R_*=E+ga_*-4g\) and use any width \(0\le\ell\le4\). Its band mass satisfies \(m(\ell)\le\min(1,\alpha+2\sqrt\ell/(\pi q_*))\). There the original angular and scalar losses are zero. Even optimizing the nonnegative weights and \(t\) in (1) can yield no more than
\[
 C_{\rm relax}=\max_{0\le z\le\sqrt2}
 \frac{[R_*\min(1,\alpha+2z^2/(\pi q_*))^3-1.958666\sqrt{2b/(3\pi)}z^3]_+^2}{2b},
 \qquad z=\ell^{1/4}.
 \tag{3}
\]
Every uniform loss from the scalar relaxation is bounded above by its optimized value at this candidate, so (3) bounds the loss obtainable with any finite number of nested widths and their limits. The angular dual, finite interval rounding and parameter search are immaterial to this ceiling.

**[구간산술 인증]** Directed subdivision of the complete \(z\)-range gives ceilings strictly below \(3.007\,10^{-8},9.475\,10^{-7},8.188\,10^{-6}\), respectively. The positive-breakpoint finite 1RSB stationary deficits exceed \(3.01650\,10^{-8},9.67228\,10^{-7},8.73977\,10^{-6}\), respectively, from [O's independent stationary equation certificates](../../certificates/verified.txt). These gaps give a counterexample to the proposed convergence of this particular relaxed scalar test to even those stationary values. **[수치만]** The corresponding all-index continuous KDK deficits are about \(3.0184872\,10^{-8},9.7117423\,10^{-7},8.8593799\,10^{-6}\), from [O's computed FRSB table](../../checks/O/comparison.csv). The continuous stationary solution has no rigorous discretization-error interval.

**[증명]** Equation (3) addresses (1), which replaces the full conditional covariance by its scalar majorant and each exact mean by a Rayleigh lower bound. The next calculation restores both terms; its obstruction is slightly weaker numerically and applies to a stronger method.

## Exact joint covariance of the one-sided projected tests

**[증명]** There is also a test of the method *before* the covariance weakening in (1). At the angular optimizer put norm-squared \(\alpha\) on one top eigenvector \(z_0\) and distribute the rest with density \(1/Q\). This realizes the same directional exponent: single out one coordinate of the uniform sphere, and use independent Dirichlet proportions in the remaining spectral bins. The singled-out bin has dimension fraction \(1/N\), hence contributes zero to \(\frac12\sum_i \rho_i\log(\nu_i/\rho_i)\) at a fixed positive mass; the change in the bulk normalization is already included in the other \(\nu_i\). One may use open mass and energy windows before the volume limit. For any fixed finite list of widths the limiting masses, moments and overlaps below follow from these bins. The angular profile includes the endpoint atom and all the bulk angular mass. The necessary *one-sided* tests at the projected directions are now evaluated jointly, using their exact post-jet covariance and individual Rayleigh marks. Use the sharp typical maximum of the pure-six field in each whole band, \(P_6\sqrt{b\rho(B_\ell)}\). Proving the shift lies under \(p_{\rm lo}\sqrt{b\rho(B_\ell)}\) for \(p_{\rm lo}=1.9586659989<P_6\) suffices even for that sharp envelope.

**[증명]** For any \(t=\sqrt\ell\in[0,2]\) set
\[
 m=\alpha+\int_0^t f(z)\,dz,\quad j=\int_0^t z^2 f(z)\,dz,\quad
 f(z)=\frac{\sqrt{4-z^2}}{\pi(q_*+\beta z^2)},\quad
 n(t)=\int_0^t \frac{z^2\sqrt{4-z^2}}{\pi}\,dz .
\]
Thus the normalized band projection \(z_\ell\) has squared overlap \(m\) with \(u\) and Rayleigh value \(2-j/m\). With \(R_*=E+ga_*-4g\) the conditional scalar mean at this direction is \(\mu(t)=R_*m^3+2g j m^2\). Use \(D(m)=1-6m^5+5m^6\). Gaussian projection away from the pure value and intrinsic tangential gradient at \(u\) gives
\[
 N\operatorname{Cov}(X(z_\ell),X(z_0)\mid{\rm jet})
   =b(\alpha/m)^3D(m),\qquad
 N\operatorname{Var}(X(z_0)\mid{\rm jet})=bD(\alpha).
\]
Indeed for any two normals \(w,w'\) this covariance divided by \(b/N\) is \((w\cdot w')^6-r^6r'^6-6r^5r'^5[(w\cdot w')-rr']\), \(r=w\cdot u,r'=w'\cdot u\). Substitute \(r=\sqrt{m}\), \(r'=\sqrt{\alpha}\), \(w\cdot w'=\sqrt{\alpha/m}\). The factorization \(D(m)=(1-m)^2(1+2m+3m^2+4m^3+5m^4)\) gives nonnegativity, and \(D'(m)=-30m^4(1-m)\le0\).

**[증명]** Tilt the conditional Gaussian field in the Cameron–Martin direction given by its residual evaluation at \(z_0\), so that the mean of this evaluation changes by \(-\kappa R_*\alpha^3\). The shifted mean at every tested projection is
\[
  \mu(t)-\kappa h(t),\qquad
 h(t)=R_*\frac{\alpha^6D(m)}{m^3D(\alpha)} .
\]
The relative entropy divided by \(N\) is the single scalar
\[
 C_{\rm CM}=\frac{\kappa^2R_*^2\alpha^6}{2bD(\alpha)}.
\]
For each fixed finite list, if \(\mu(t)-\kappa h(t)<p_{\rm lo}\sqrt{b\,n(t)}\) for the entire \(t\)-interval, then all scalar inequalities hold with high probability in the tilted Gaussian law: all variances are at most \(b/N\). Under that law the log likelihood ratio divided by \(N\) concentrates at \(C_{\rm CM}\), since it is an affine Gaussian of variance \(2N C_{\rm CM}\) before division by \(N\). Restricting to its typical values yields an original conditional probability at least \(\exp[-N(C_{\rm CM}+o(1))]\), in the exponential-rate sense. Approximate directions and windows by finite bins at fixed order of hierarchy; the strictly negative certification margin lets their errors tend to zero. This also permits the usual determinant gate: shifting the jet-orthogonal tensor feature of \(z_0\) gives an ambient tangent Hessian change of rank at most one. The removed full-jet component has zero tangent-tangent Hessian and the shifted pure value at \(u\) is unchanged. The shifted conditional tangent GOE retains its bulk log potential under this bounded rank-one deformation, by the common-compression and Wegner argument of [P](../../sections/sixth-lower.tex). Thus testing only these one-sided projected inequalities cannot give a decrement larger than \(C_{\rm CM}\), even on letting the number of cuts tend to infinity after volume. This statement concerns substituting necessary scalar tests for the full supremum event. It does not estimate the probability of the full supremum event itself under the tilt.

**[구간산술 인증]** The functions \(\mu,n\) are increasing and \(h\) decreases. On each subinterval \([v,w]\) the certificate tests \(\mu(w)-\kappa h(w)-p_{\rm lo}\sqrt{b\,n(v)}<0\). The integrals have explicit primitives. For \(\phi=\arcsin(t/2)\), let \(J=\arctan(\sqrt{(q_*+4\beta)/q_*}\tan\phi)/\sqrt{q_*(q_*+4\beta)}\). Then \(m-\alpha=[(4+q_*/\beta)J-\phi/\beta]/\pi,\ j=[(2\phi+\sin 2\phi)/\pi-q_*(m-\alpha)]/\beta,\ n=(2\phi-\sin(4\phi)/2)/\pi\). At the right endpoint the mass is one, \(j=2-a_*\). The smaller artificial shift in each row gives a genuine positive excess over the envelope, at the stated width. [Complete directed check](../../checks/Q/upper_joint.py)

| \(E\) | \(\kappa\) | Whole-width cover cells | \(C_{\rm CM}\), rounded up | Failing \(\kappa\), width |
|---:|---:|---:|---:|---|
| 1.60 | 1.00166 | 194 | \(3.015782\,10^{-8}\) | \(1.0013,\ 8649/10^{12}\) |
| 1.63 | 1.00975 | 171 | \(9.644052\,10^{-7}\) | \(1.008,\ 361/400000000\) |
| 1.66 | 1.0281 | 208 | \(8.617838\,10^{-6}\) | \(1.022,\ 1521/10^{8}\) |

**[증명·구간산술 인증]** In particular the exact projected-scalar test at \(1.60\) remains strictly above the certified positive-breakpoint finite 1RSB action, with separation greater than \(7.1\,10^{-12}\), since its exponent is at least \(U-C_{\rm CM}\) and the certified finite action is below \(U-3.01650\,10^{-8}\). This obstruction applies to arbitrary width placement and exact correlations between the selected projections. This test uses only the upper inequalities at the projected root directions. Simultaneous lower inequalities at those directions can impose extra restrictions: at \(\ell\downarrow0\), the trial shift leaves a strictly negative mean \((1-\kappa)R_*\alpha^3\). The [clipped Brownian construction](two-sided.md) uses a different shift to cover both signs; it also identifies a pair of bulk gradient measurements that exclude its particular trial. Full tensor marks on a band of nonvanishing width, additional directions or derivative tests also fall outside this calculation. The one-sided supremum constant \(P_6\) for the whole band is sharp. **[수치만]** A check with a Gaussian frame regression at direct angular quadrature nodes is in [upper_independent.py](../../checks/Q/upper_independent.py).
