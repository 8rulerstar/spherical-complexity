# Independent check of the relative-ground entropy bound

[증명] The square-root estimate and its coefficient in [PROOF.md](PROOF.md) follow for the hollow SK energy normalization used there. I checked the random-field assumption and the support-point identities in the cited PDFs. Two refinements follow. There is an explicit correction valid for every fixed \(\beta>0\), and the unrestricted shell bound has a strictly negative correction of order \((P-e)^{3/2}\) near the endpoint, with a nonexplicit coefficient. The existing Gibbs stability lemma supplies an additional stable-state correction.

## Audit of the four inputs

- [증명] In Bernoulli logit coordinates \(L=\frac12\log(U/(1-U))\), \(\Pr(L>x)=(1+e^{2x})^{-1}\). Integrating the two-sided tail gives \(E L^2=4\int_0^\infty x/(1+e^{2x})\,dx=\sum_{k\ge1}(-1)^{k-1}/k^2=\pi^2/12\). The factor \(1/2\) is essential. For constants \(A,B\), differentiating \(E\max(A+L,B-L)\) in \(A\) gives the logistic derivative of the binary log-sum. Their constants agree as \(A\to-\infty\). For the induction, at each outer spin apply the induction upper inside both branches and Jensen to the convex, coordinatewise increasing maximum with a *common* set of subsequent noises. This gives the stated direction. The centered per-site Gumbel result also includes the binary special case. [Hazan and Jaakkola, Corollary 1](https://arxiv.org/pdf/1206.6410)
- [증명] Sellke's model assumes an external-field law of finite second moment and iid coordinates. His equation (1.2) evaluates \(E\Phi_\gamma(0,h)\) for the actual law, and Theorem 1 takes the infimum over the same class as in zero field. Thus the zero-field minimizer is admissible for the independent logistic field. The pure SK covariance \(nR^2/2\) differs from the hollow covariance by the constant \(1/2\), which can be represented by an independent common normal; it does not alter the expected maximum. Fixed \(\beta\) is held before passing in \(n\). [Sellke, model and Theorem 1](https://arxiv.org/pdf/2105.03506#page=4)
- [증명] In Chen, Handschy and Lerman, Theorem 6 says the minimizer is nonzero, Proposition 3 gives (22) and (23) on its support, and Section 3.2 explicitly proves the zero-field bottom is zero using (34), (35) and a fixed-point argument. The independent strict Poincaré proof in the note also applies to SK: if the bottom \(q_0>0\), there is zero drift before \(q_0\); for \(g(z)=\Phi_x(q_0,\sqrt{q_0}z)\), oddness makes \(E g=0\) and (22) gives \(E g^2=q_0\). Boundedness and positive variance exclude every affine function. Strict Gaussian Poincaré then contradicts (23) since \(\xi''=1\). At zero temperature and zero field, \(Q''(0)^2\le1\). [Chen, Handschy and Lerman, Proposition 3](https://arxiv.org/pdf/1609.04368#page=14) · [Direct zero-field statement in Section 3.2](https://arxiv.org/pdf/1609.04368#page=18)
- [증명] With \(\tau=1-t\), \(u=\Phi_x\), its curvature \(w=u_{xx}\) obeys \(w_\tau=w_{xx}/2+\gamma u w_x+3\gamma u_x w\). For smooth terminal data, oddness gives zero at the origin and the initial sign comes from differentiating \(\tanh(\eta x)\) twice. The zeroth-order coefficient can be bounded on each step before applying maximum comparison on the half-line. Bounded spatial derivatives permit stopping at a distant upper boundary and letting it go to infinity. For unbounded \(\gamma\), Proposition 2(i) gives uniform convergence of the potentials and Proposition 2(ii) gives continuity of all spatial derivatives at times bounded away from the terminal time, including time zero. Passing the third-derivative inequality distributionally in space is valid. Hence \(Q''(x)\le Q''(0)\) for \(x>0\). The operator coefficient, time direction and step discontinuities all give the claimed sign. [Chen, Handschy and Lerman, Proposition 2](https://arxiv.org/pdf/1609.04368#page=9)

## Explicit correction and the stable subset

[증명] The zero-temperature potential is 1-Lipschitz in the external field: translation of the terminal data by \(a\) moves it by at most \(|a|\), and the Parisi transforms preserve the uniform distance bound. Since \(Q'(0)=0\) and \(Q''\le1\), integration of \(Q'(x)\le\min(x,1)\) on the positive half-line yields
\[
 Q(x)-Q(0)\le\tfrac12[x^2-(|x|-1)_+^2].
\]
Therefore, with \(T(\beta)=\sum_{k\ge1}(-1)^{k-1}e^{-2k\beta}/k^2\),
\[
 p(\beta)-\beta P\le\frac{\pi^2/12-T(\beta)}{2\beta}.
\]
Indeed \(E[(|L|-\beta)_+^2]=4\int_\beta^\infty(z-\beta)/(1+e^{2z})\,dz=T(\beta)>0\). The alternating series gives a fully explicit lower on the correction using its two leading terms.

[증명] For \(.65<e<P\) set \(d=P-e\), \(B=\pi/\sqrt{24d}\). The Gibbs stability lemma on the full cube gives the stable-only estimate
\[
 \overline s_{\rm stable}(e)\le
 \left[\frac{\pi}{\sqrt6}\sqrt d-
        \frac{T(B)}{2B}-\kappa(B)\right]_+,
 \qquad \kappa(B)=
 \frac{(1+e^{8.2B})^{-3}}{3200\cdot9600^2(1+B)^2}.
\]
To verify applicability, a sufficiently small neighborhood of \(e\) lies above .65. In the block lemma the conditional product law on at least \(k/200\) moderate sites has independent mismatch probabilities \(\ge(1+e^{8.2B})^{-1}\), and the internal-energy reweighting loses at most half the Chernoff exponent. After local limits this gives the displayed \(\kappa\). These two explicit corrections are exponentially small in \(1/\sqrt d\) near the endpoint. [Stable Gibbs block argument](../endpoint/BLOCK.md)

## A quartic saving in the zero-field trial

[증명] In fact \(Q''''(0)<0\). Here is a justification that keeps the approximation of \(\gamma_*\) away from the singular final time. In reversed time put \(f=-u_{xx}\). On \(x>0\), \(f\ge0\) as above, \(f(\tau,0)=0\), and, with \(b=\gamma u\ge0,\ c=3\gamma u_x\ge0\),
\[
 f_\tau=f_{xx}/2+b f_x+c f .
\]
At reversed time \(\tau_0=1/4\), the limiting \(f\) is strictly positive on some compact interval in \((0,\infty)\): if it vanished everywhere, the bounded odd \(u(\tau_0,\cdot)\) would be affine on the half-line and identically zero. The potential would then be constant, contrary to \(\Phi(t,x)\ge E|x+\sqrt{1-t}\,Z|\), obtained by choosing zero control. This uses the stochastic control representation (9). Choose a bounded step approximating sequence from Proposition 2(iii); uniform convergence of the third derivatives on this interval gives a uniform positive lower there. Monotonicity of the step functions and local weak convergence give a common finite bound on \(\gamma\) for forward times \(t\le3/4\), hence on \(b\) throughout the following argument. The initial bound also holds for step solutions with the nonsmooth terminal \(|x|\) since \(\tau_0>0\). [Chen, Handschy and Lerman, Proposition 2(iii) and Theorem 5](https://arxiv.org/pdf/1609.04368#page=9)

Fix a small \(a>0\). For \(1/2\le\tau\le1\), killed Feynman-Kac on the half-line gives \(f(\tau,a)\ge h_a>0\) uniformly in these step approximants. For details, the Brownian probability of remaining positive and ending in the chosen interval after time \(\tau-\tau_0\in[1/4,3/4]\) has positive minimum by the reflected heat kernel. Adding the bounded, time-dependent drift reduces the probability by at most a Cauchy-Schwarz change of measure: if \(|b|\le M\) and the Brownian probability is \(p\), the drifted probability is at least \(p^2e^{-M^2(\tau-\tau_0)}\). The potential factor is at least one. This argument also applies with a remote absorbing boundary removed by monotone convergence.

On \(0\le x\le a\), starting at \(\tau=1/2\), compare \(f\) to the heat solution \(g\) with zero initial data, boundary value 0 at the left and \(h_a\) at the right. This heat solution increases with \(x\), by the stopped Brownian representation, and is nonnegative. Thus \(b g_x+c g\ge0\) and \(g\) is a subsolution. At elapsed time \(T=1/2\) its inward derivative is
\[
 g_x(T,0)=\frac{h_a}{a}\left[1+2\sum_{j\ge1}(-1)^j
 e^{-j^2\pi^2 T/(2a^2)}\right]>h_a/(2a)
\]
for sufficiently small fixed \(a\), by the Dirichlet sine series. Passing \(f\ge g\) to the limit and differentiating the inequality from the right at their common zero yields \(-Q''''(0)>0\).

[증명] Smoothness, evenness, \(Q''(0)\le1\), and that strict fourth derivative imply \(Q(x)-Q(0)\le x^2/2-c_0 x^4\) on a fixed neighborhood of zero for some \(c_0>0\). For sufficiently large \(\beta\), use this inequality on \(1\le |L|\le2\) and the global quadratic bound elsewhere. This yields an independent internal deduction
\[
 p(\beta)-\beta P\le\frac{\pi^2}{24\beta}-\frac{c_1}{\beta^3},\qquad
 \overline s_{\rm all}(P-d)\le \frac{\pi}{\sqrt6}\sqrt d-c_2d^{3/2}
 \quad(0<d<d_0),
\]
with \(c_1,c_2,d_0>0\) unquantified. The same choice of \(B\) as above suffices. For the stable count above .65 the block correction \(\kappa(B)\) can also be subtracted. The square-root remains an upper on the leading order; neither estimate gives a matching lower or the actual endpoint exponent.
