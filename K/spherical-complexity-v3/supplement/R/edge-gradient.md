# A root-adaptive edge gradient bound

**[증명]** Use the normalized pure field \(X\) with covariance \(b(u\cdot v)^p/N\), \(p=6,b=.3\), mixed field \(g u^\top M u+X(u)\) on the unit sphere, \(g=\sqrt{.35}\). Condition throughout on a typical quadratic matrix. Spectral intervals refer to its eigenspaces. Write \(B_\eta=[2-\eta,\infty)\), \(z=P_{B_\eta}u/\sqrt m\), \(m=\|P_{B_\eta}u\|^2\), \(a=u^\top Mu\), \(x_z=z^\top Mz\), \(R_z=E+ga-2gx_z\), \(d_0=pb\). The finitely many intervals \(I_j\) are disjoint from each other and from \(B_\eta\). All limits take volume before shrinking fixed intervals or tolerances. The direction measure of \(u\) is \(\nu=\sum_i u_i^2\delta_{\lambda_i}\).

## Sample-wide marks

**[증명]** Let \(v=\rho(B_\eta)\), \(h_j=\rho(I_j)\). With a fixed positive slack, with probability tending to one the following bounds hold simultaneously for **every** unit \(z\) in the edge subspace:
\[
 |X(z)|\le T=P_6\sqrt{bv}+\text{slack},\qquad
 \|\Pi_{I_j}\nabla X(z)\|\le H_j=\sqrt{d_0}(\sqrt{h_j}+\sqrt{(p-1)v})+\text{slack}.
\]
The scalar bound is the pure spherical ground constant applied to the independent restriction, as in Q. For the second bound take the supremum of \(\langle w,\nabla X(z)\rangle\) over unit \(w\) in the specified bulk interval. Its rescaled covariance is \((z\cdot z')^{p-1}(w\cdot w')\). For \(r,t\in[-1,1]\), \(1-r^{p-1}t\le (1-t)+(p-1)(1-r)\). Gaussian comparison therefore bounds its expected supremum by that of \(\sqrt{d_0/N}(v_1\cdot w+\sqrt{p-1}\,v_2\cdot z)\) for independent standard normal vectors, at most \(\sqrt{d_0/N}(\sqrt{\operatorname{rank}I_j}+\sqrt{(p-1)\operatorname{rank}B_\eta})\). The comparison follows on finite nets by interpolating Gaussian soft maxima. The derivative is a positive weighted sum of differences of the squared increments. Let the soft-max temperature go to zero and then refine nets. Gaussian concentration with Lipschitz constant \(\sqrt{d_0/N}\), the semicircle law and a finite union bound give the statement. No assumption that the maximizing root direction is fixed independently of \(X\) is needed. [Q's pure constant](../Q/pure_cap.md)

## Marked Rice upper

**[증명]** For \(0<m<1\) define \(D=1-pm^{p-1}+(p-1)m^p\). At the mixed root jet the conditional pure value \(X(z)\) has mean \(m^{p/2}R_z\) and variance \(bD/N\). Given its value \(w\), the bulk gradient mean in any \(I_j\) is
\[
 m^{(p-1)/2}\Pi_{I_j}(C(w)-2gM)u,\qquad
 C(w)=p(E+ga)-2g(p-1)x_z+
 \frac{p(p-1)m^{(p-2)/2}(1-m)}D\,[m^{p/2}R_z-w].
\]
Indeed \(N\operatorname{Var}(\nabla X(u))=d_0[I+(p-1)uu^\top]\), with target \(p(E-ga)u-2g(M-aI)u\). The cross block to \(\nabla X(z)\), multiplied by \(N\), is \(d_0[r^{p-1}I+(p-1)r^{p-2}uz^\top]\), \(r=\sqrt m\). Multiplying the inverse root covariance gives the first two terms of \(C\). The post-root covariance of the exterior gradient with the scalar \(X(z)\) is \(-d_0(p-1)r^{2p-3}(1-m)\Pi_I u/N\), giving the displayed correction. The covariance on the joint bulk gradient cannot exceed its pre-regression value \(d_0 I/N\).

**[증명]** The squared distance of this mean from the product of the balls of radii \(H_j\) is \(\sum_j([\|\mu_j\|-H_j]_+)^2\). If positive, project the Gaussian fluctuation onto the unit vector from the nearest point in the product to that mean. The product lies in a single half-space whose normal fluctuation variance is at most \(d_0/N\). Thus the one-point upper loses at least
\[
 {\cal D}_{\eta}(\nu)=
 \inf_{|w|\le T}\left\{
 \frac{(m^{p/2}R_z-w)^2}{2bD}+
 \frac1{2d_0}\sum_j
 \left[m^{(p-1)/2}
 \sqrt{\int_{I_j}(C(w)-2gx)^2\,d\nu(x)}-H_j\right]_+^2
 \right\}. \tag{1}
\]
Integrating the scalar density over its interval adds a subexponential prefactor for fixed \(0<m<1\). One may always use cost zero near the singular endpoints. Combining with O's angular entropy one-point rate \(J(E,\nu)\), its superexponential determinant **upper** tail at bounded marks, Markov on the count restricted to the common event, and the vanishing probability of its complement gives a variational upper using \(J-{\cal D}_\eta\). Equivalently one can first use finite bins and upper neighborhood envelopes, then shrink bin widths, energy window and common slack. No conditional independence of the determinant is invoked. To combine more marks, condition on the common vector before applying the probability estimate. Simply adding costs from two marginal upper bounds is not justified. [Reference Rice and determinant argument](../../sections/sixth-upper.tex)

## Exclusion of the original maximizing profile

**[증명]** At the optimizer of the unmarked spectral upper \(U\), let \(a=a_*(E),\ \nu_*=\rho/Q+\alpha\delta_2\), \(Q(x)=(2-x)[q_0+\beta(2-x)]\) as in Q. Here \(\beta=7/9\), \(R=E+g(a-4)\). For \(\eta\downarrow0\), \(m\to\alpha\), \(x_z\to2\), \(T\to0\), \(H_j\to\sqrt{d_0h_j}\), and
\[
 C=6R+4g+30R\alpha^5(1-\alpha)/D(\alpha),\qquad C_0=R^2\alpha^6/(2bD(\alpha)).
\]
Set \(w_*=\alpha^5(C-4g)^2/(d_0 q_0)\). For \(j=1,\dots,15\), use the fixed disjoint intervals with
\[
 \sqrt{2-x}\ \in\ [\sqrt{w_*}\,j/16,\sqrt{w_*}\,(j+1)/16].
\]
A shared endpoint is counted once. They are chosen once for each energy; all are separated from 2. In the limit, (1) is \(C_0+B\) with
\[
 B=\frac{1}{2d_0}\sum_j
 \left[\sqrt{\alpha^5\int_{I_j}(C-2gx)^2\,d\rho/Q}
             -\sqrt{d_0\rho(I_j)}\right]_+^2.
\]
The one-point exponent of this angular saddle is consequently at most \(U-C_0-B\). The same exclusion with any strict smaller numerical gap applies in a weak neighborhood of this profile for some fixed positive \(\eta\) and slack. To see this, first choose \(\eta\) and slack using the strict limit inequality. The band masses, first two bulk moments and bounded cutoffs are continuous at \(\nu_*\) because the interior cuts are not atoms. The interval infimum is continuous there, and the angular log-density entropy is upper semicontinuous by its finite-bin/entropy-dual expression. This also covers atoms distributed among several edge eigenvectors. It does not quantify the domain of that neighborhood.

| Energy | \(w_*\) | Additional loss \(B\) | Lower bound on \(A_4-(U-C_0-B)\) |
|---:|---:|---:|---:|
| 1.60 | \(5.02226249\,10^{-6}\) | \(9.80815155\,10^{-10}\) | \(8.5393\,10^{-10}\) |
| 1.63 | \(9.00701936\,10^{-5}\) | \(7.44948773\,10^{-8}\) | \(4.9202\,10^{-8}\) |
| 1.66 | \(5.37243905\,10^{-4}\) | \(1.08534579\,10^{-6}\) | \(3.7950\,10^{-7}\) |

**[구간산술 인증]** \(A_4\) is the certified four-step stationary action in Q. The first two columns of calculated constants are shown to nearest for reading. The last column is rounded downward. Directed analytic quadrature in \(\sqrt{2-x}\), with an outward scalar root enclosure and the uncertainty in \(A_4\), yields each strict difference. Increasing the displayed loss margin to \(9\,10^{-10},5\,10^{-8},4\,10^{-7}\) respectively fails in this distance-bound calculation. **[수치만]** A separate program computes \(C\) by inverting the original Gaussian covariance in a three-coordinate frame and the shell integrals in the angle \(x=2\cos\theta\). [Directed certificate](../../checks/R/edge_gradient.py) · [Independent regression](../../checks/R/edge_independent.py)

**[구간산술 인증]** At positive probe widths \(10^{-11},10^{-10},10^{-9}\) at the respective energies, using the original all-direction ceilings, the certified saddle exclusions are greater than \(8.51\,10^{-10},4.91\,10^{-8},3.77\,10^{-7}\). Allow the observed scalar anywhere in its entire interval, use \(2-\eta\le x_z\le2,\ \alpha\le m\le\alpha+2\sqrt\eta/(\pi q_0)\), and retain the square-root rank term in every gradient ceiling. Enlarging the cap at 1.66 to \(1.88\,10^{-6}\) makes the same lower estimator for the exclusion negative. [Finite-width calculation](../../checks/R/finite_edge.py)

**[증명]** There is a limitation to using only a shrinking root-projection band in (1). For a fixed atomless trial profile \(f\rho\) obtained by smearing \(\alpha\) in a small but positive edge band, \(m\to0\). Taking \(w=0\) makes the scalar term \(O(m^6)\) and the sum at most \(O(m^5)\), since \(\sum_j\nu(I_j)\le1\) and \(C(0)\) stays bounded. The same bound holds with arbitrarily many disjoint bulk bins. Such profiles have \(J\uparrow U\) as their smearing width tends to zero, by the edge entropy calculation in Q. Thus \(\lim_{\eta\downarrow0}\sup_\nu[J-{\cal D}_\eta]=U\) for this explicit single-scale penalty, although the limiting optimizer itself is strictly excluded at the computed precision. This proves why optimizing after substituting the atomic saddle into (1) would give an invalid global upper. Observing nonvanishing and multiple scales at once requires a different joint estimate.
