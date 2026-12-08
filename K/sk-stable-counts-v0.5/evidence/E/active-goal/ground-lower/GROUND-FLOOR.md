# A martingale lower bound for the SK ground energy

[증명] For \(H(x)=n^{-1/2}\sum_{i<j}g_{ij}x_ix_j\), the limiting ground depth satisfies
\[
 P\ge B(1/2,3/4)/\pi>0.76275976350 .
\]
[구간산술 인증] The constant-mass construction below improves this to \(P>0.76307316\). Together with the [independent zero-temperature ceiling](GROUND-CEILING.md) this gives
\[
 0.76307316<P<0.763167018134 .
\] Ground-energy bounds concern the unconstrained maximum. Knowing that \(e<P\) does not by itself count stable configurations at \(e\).

## A control valid for every Parisi trial

[증명] In the zero-temperature Parisi formula with \(\xi(t)=t^2/2\), every nondecreasing bounded step mass \(\gamma\) and Brownian-adapted control \(|u_s|\le1\) satisfy
\[
 \mathcal P(\gamma)\ge E\left|W_1+\int_0^1\gamma_s u_s\,ds\right|
 -\tfrac12\int_0^1\gamma_s(Eu_s^2+s)ds .
\]
Apply Itô's formula at \(W_t+\int_0^t\gamma_su_sds\) to the backward solution with terminal \(|x|\), and complete a square. Approximate the absolute value by smooth 1-Lipschitz convex functions to justify the terminal endpoint. Step trials suffice to compute the ground infimum by continuity. If \(u_s\) is a bounded martingale with \(Eu_s^2=s\), then \(|x|\ge u_1 x\) and \(E u_1 u_s=Eu_s^2\) cancel both integrated costs. Thus
\[
 P\ge E[u_1 W_1].
\]
This direct proof uses the same control for every trial. It requires no minimizer regularity. [Auffinger and Chen, Theorem 1 and Lemma 3](https://arxiv.org/pdf/1606.05335) · [Related dual formulation, Mourrat, Theorems 1 and 3](https://perso.ens-lyon.fr/jean-christophe.mourrat/uninverting.pdf)

[증명] Build such a control from a Brownian martingale \(d\alpha_t=\sigma_t dB_t\), \(|\alpha|\le1\), \(\alpha_0=0,\ |\alpha_1|=1\). Suppose \(M(t)=E\alpha_t^2\) is differentiable with \(M'(t)=E\sigma_t^2>0\) on the open interval. Its endpoints are zero and one. With \(s=M(t)\), define \(W_s=\int_0^{M^{-1}(s)}\sqrt{M'(t)}dB_t\). This deterministic time-change is a Brownian motion by its centered independent increments and variance \(s\), and its history generates that of \(B\) up to \(t\) because the deterministic multiplier is strictly positive. Hence \(u_s=\alpha_{M^{-1}(s)}\) is admissible and, by Itô isometry,
\[
 P\ge L:=\int_0^1 E\sigma_t\sqrt{E\sigma_t^2}\,dt .
\]
All endpoint integrals exist by Cauchy-Schwarz and \(\int E\sigma_t^2 dt=1\).

For the elementary choice \(\alpha_t=E[\operatorname{sgn}B_1\mid B_t]\), \(E\sigma_t=2G_1(0)=\sqrt{2/\pi}\) by Gaussian convolution. Two independent continuations from time \(t\) are standard normal with correlation \(t\). The angle of the equal-sign sectors of their underlying two-dimensional standard Gaussian gives \(M(t)=(2/\pi)\arcsin t\). Substitution gives the beta-integral stated above.

The calibrated martingale condition and its energy objective are closely related to El Alaoui, Montanari and Sellke's incremental-message-passing variational principle. The present lower argument applies the control inequality directly. It does not analyze the algorithm or its stopping rule. [El Alaoui, Montanari and Sellke, Section 4 and equations (3.6), (6.21)](https://arxiv.org/pdf/2001.00904)

## A tractable deformed martingale

[증명] Fix \(c=.85\), \(w=1-t\), and put
\[
 Z(t,x)=E e^{c|x+\sqrt w G|},\quad F=c^{-1}\log Z,\quad
 Z_0=Z(0,0)=2e^{c^2/2}\Phi(c).
\]
Apply the Gaussian heat-kernel transform to give the Markov transition density \(G_{t-s}(y-x)Z(t,y)/Z(s,x)\). From zero the time-\(t\) marginal is \(G_t(x)Z(t,x)/Z_0\). Its driving Brownian motion \(B\) satisfies \(dX_t=cF_x(t,X_t)dt+dB_t\). The process \(\alpha_t=F_x(t,X_t)\) is a bounded martingale with stochastic differential coefficient \(\sigma_t=F_{xx}(t,X_t)\). Equivalently it is the conditional mean of the terminal sign under the heat-kernel transform, by differentiating \(Z\). The endpoint has a continuous density, so \(\alpha_1=\operatorname{sgn}X_1\) almost surely. The distributional identity \((e^{c|x|})''=c^2e^{c|x|}+2c\delta_0\) gives
\[
 \sigma(t,x)=c(1-F_x^2)+2G_w(x)/Z(t,x)>0 .
\]

Write \(a=\sqrt t,\ z=\sqrt w\) and integrate over \(x=az y\), \(y\ge0\), by symmetry. Define
\[
 D_\pm=e^{\pm caz y+c^2 z^2/2}\Phi(\pm a y+c z),\quad
 Z=D_++D_-,\quad B=4cz D_+D_-/Z^2+2\varphi(a y)/Z.
\]
Here \(F_x=(D_+-D_-)/Z\), and \(B=z\sigma\). For \(j=1,2\) set \(K_j=2\int_0^\infty \varphi(z y) Z B^jdy/Z_0\). Then \(E\sigma_t=K_1\), \(E\sigma_t^2=K_2/z\). Remove endpoint singularities with \(v\in[0,1]\), \(u=1-v^2\), \(d=1+u^2\), \(a=2u/d\), \(z=v^2(2-v^2)/d\). The objective becomes the positive integral
\[
 L=\int_0^1 {8v^2 a\over d}\sqrt{(2-v^2)/d}\ K_1(v)\sqrt{K_2(v)}\,dv .
\]
Restrict both \(y\) integrals to \([0,7]\) to obtain a rigorous lower estimator \(L_7\), since the real integrands are nonnegative. This avoids any assumption on the discarded tail.

One check on the normalization applies to an arbitrary bounded nondecreasing step mass. Let \(M(t)=E\alpha_t^2\), \(H(t)=E\sigma_t\) for the terminal-sign martingale driven by its own heat-kernel transform. The optimal-control identity gives \(\mathcal P(\gamma)=\int H+\tfrac12\int\gamma(M-t)\). Differentiating the backward PDE twice and following the drift gives \(H'=-\gamma E\sigma_t^2=-\gamma M'\) inside every step. The terminal value of \(H\) is finite for a finite last mass since the smoothed absolute-value cusp is integrated against a bounded endpoint density. Alternatively, on a positive-length final step at \(s<t<1\), \(H(t)=H(s)-\gamma(M(t)-M(s))\) by that identity, so its endpoint limit exists and is finite. The spatial derivatives and diffusion are continuous at interior interfaces. With \(M(0)=0\), \(M(1)=1\), integration by parts then gives
\[
 \mathcal P(\gamma)-L
 =\tfrac12\int_0^1 H(t)(1-\sqrt{M'(t)})^2dt
 +\tfrac14\int_{[0,1]}(M(t)-t)^2\,d\gamma(t).
\]
Both terms are nonnegative. No closeness of the true minimizer is needed for the one-mass certificate.

## Directed integration

[구간산술 인증] [martingale_cert.py](martingale_cert.py) integrates the compact positive estimator. For an order-\(n\) Gauss-Legendre rule on a panel of width \(h\), use the exact Gauss remainder and Cauchy's derivative estimate on discs of radius \(r\) to bound the absolute error by
\[
 h\,(h/r)^{2n}\sup |f|/\left[(2n+1)\binom{2n}{n}^2\right].
\]
For inner integrals at each real outer Gauss node, complex rectangular balls enclose every required disc in \(y\), and meromorphic quotients must give a finite enclosure. The same method in the outer variable uses a rectangular ball for \(v\). To enclose both \(K_j(v)\) there, integrate their complex range over each real \(y\)-panel by interval rectangles. The analytic square-root flag checks the branch for \(\sqrt{K_2}\) throughout each outer ball. Finiteness of the intermediary meromorphic quotients certifies the absence of poles on all the required integration rectangles. Subdivision is needed if these tests cannot certify analyticity. On compact pole-free boxes the parameter integrals are holomorphic by dominated convergence. All nodes, weights, error factors, exponentials and Gaussian CDFs are evaluated in Arb or Acb. [Directed mesh](martingale-144.log) · [Refined mesh](martingale-192.log)

[수치만] A separate double Gauss-Legendre computation uses \(t=1-z^4\), integrates \(y\) up to 13, and applies the SciPy Gaussian CDF directly. It gives \(L\approx0.76307316856\) at \(c=.85\). [Independent evaluator](lower_martingale.py)

~~~sh
python3 -B martingale_cert.py 144 100 8
python3 -B martingale_cert.py 192 114 9
python3 -B lower_martingale.py
~~~
