# A shared upper spectral band at depths .74 and .75

[증명] Let \(U=.042002494586929583\ldots\) denote the scalar spectral upper at depth .75 and zero margin under the full-cube hollow SK convention. This calculation adds a constraint on an entire upper spectral subspace. The bound applies to the local typical upper and to the local upper of \(n^{-1}E\log(1+Z)\), with \(n\to\infty\) before the energy tolerance tends to zero. The companion [scalar calculation](../spectral/PROOF.md) defines the normalization.

[구간산술 인증] The directed cover gives
\[
 \overline s(.75)\le U-.00025<.041752494586930 .
\]
At zero margin the competitor trial is a truncated Gaussian field and an independent conditional residual. The output certifies a bound on the typical complexity, not a prediction of its value. [Directed calculation](upper250.log) · [Real quadrature check](replay.log)

## A necessary test for every direction in the same band

[증명] In the full GOE take \(B=[2-b,\infty)\), \(b=.005\), and \(k=2\). On a typical spectrum the dimension of its upper band divided by \(n\) is at most \(\beta+o(1)\), \(\beta=2b^{3/2}/(3\pi)\). The band subspace has Haar orientation. With probability tending to one, simultaneously for all its unit vectors \(z\),
\[
 n^{-1}\sum_i\cos(k\sqrt n z_i)\ge c_0,\qquad c_0=.11867 .
\]
For a fixed direction use independent standard Gaussian entries and a shell of empirical squared norm near one. Its direction is independent of the norm. Normalization changes the cosine average by \(o_\epsilon(1)\) on a shell of width \(\epsilon\), and the shell probability tends to one. Exponentiate minus the cosine with scalar \(\tau=.045\) and multiply by the shell factor \(\exp[n\gamma(\overline{G^2}-1)]\), \(\gamma=-.0125\). For a random \(X\in[-1,1]\) and \(t\ge0\),
\[
 \log E\exp[t(X-EX)]\le \operatorname{Var}(X)(e^{2t}-1-2t)/4 .
\]
Taylor's series and \(|X-EX|\le2\) prove this bound. It also applies to \(-X\). Put \(V=(1-2\gamma)^{-1}\), \(\mu=e^{-k^2V/2}\), \(w=(1+e^{-2k^2V})/2-\mu^2\). The log moment of the exponential test is at most
\[
 L=-\gamma-\tfrac12\log(1-2\gamma)-\tau\mu+w(e^{2\tau}-1-2\tau)/4 .
\]

[증명] Use a Euclidean net of radius \(r=.0166\) inside the band. At a minimizing unit vector the intrinsic gradient of the cosine average vanishes. Along a unit-speed great circle the absolute second derivative is at most \(k^2+k\) by Cauchy-Schwarz. A nearest net point therefore has average at most the minimum plus \(\Delta=(k^2+k)(1.001r)^2/2\), since its geodesic distance is at most \(2\arcsin(r/2)\le1.001r\). In band dimension one the two directions have the same cosine. A union bound costs \(\beta\log(1+2/r)\) per site. The directed comparison is
\[
  L+\tau(c_0+\Delta)+\beta\log(1+2/r)<-2.37\cdot10^{-6}.
\]
It persists on sufficiently small positive shells. Raising \(c_0\) by .0002 fails the same comparison. The event is unaltered by every spin sign gauge. It is imposed once on the randomness, at no typical exponential count cost.

## Cost at the observed band mass

[증명] Write \(m=1.5,\ d=2-m=.5,\ v\) for the field variance and \(\nu\) for the tagged spin's directional spectral law. Let \(p=\nu(B)\), and, for \(p>0\), \(h=\int_B x\,d\nu/p-m\). Thus \(d-b\le h\le d\). The regular and singular parts of a limiting band mass at its cut are permitted, as detailed below. The scalar optimizer is \(v_*=.66047152130043\ldots,\ u_*=v_*/d-1\). On \(.62\le v\le.705\), \(r_0=m-v/d\) is positive and less than one. Put
\[
 P(x)=(2-x)(1+r_0^2-r_0 x)/d,\quad
 A=d/(1-r_0)^2,\quad p_v=1-d/(1-r_0).
\]
The fixed-\(v\) spectral saddle is \(P^{-1}\sigma+p_v\delta_2\), where \(\sigma\) is semicircle measure. For every competing \(\nu\), \(\mu=P\nu\) has total mass one and \(I(\nu)-I_v=\frac12D(\sigma\Vert\mu)\). [Spectral identity](../directions/PROOF.md)

[증명] Set \(F=\mathbf1_{B^c}/P\); then \(E_\mu F=1-p\), and \(E_\sigma F=1-p_v-\int_B P^{-1}d\sigma\). The latter regular mass is at least
\[
 R=\frac{d\sqrt{4-b}\sqrt b}{\pi((1-r_0)^2+r_0b)} .
\]
Indeed at \(t=2-x\), \(d\sigma=\sqrt{t(4-t)}dt/(2\pi)\), \(P=t((1-r_0)^2+r_0t)/d\). Outside the band \(F\le A/t\). For each integer \(j\ge2\),
\[
 E_\sigma F^j\le A^j b^{3/2-j}/[\pi(j-3/2)].
\]
Test the entropy inequality with the positive function \(1-\theta F\), \(\theta=\rho b/A\), \(0<\rho\le1\). The endpoint \(\rho=1\) follows by continuity from below. Expand \(E_\sigma\log(1-\theta F)\) and use \(-\log(1-\theta(1-p))\ge\theta(1-p)+\theta^2(1-p)^2/2\). A spectral loss available *in addition* to the scalar upper's fixed-variance cost is
\[
 K_B(v,p)=\max_{\rho}\frac12\left[\theta(p_v+R-p)+\theta^2(1-p)^2/2
                   -b^{3/2}J(\rho)/\pi\right]_+,
 \quad J(\rho)=\sum_{j=2}^{\infty}\frac{\rho^j}{j(j-3/2)} .
\]
The checker uses eight choices of \(\rho\). For \(\rho<1\), \(J=\frac23[\rho^{3/2}\log((1+\sqrt\rho)/(1-\sqrt\rho))+\log(1-\rho)+\rho]\); \(J(1)=\frac23(1+2\log2)\). If subsequential limits of inside and outside submeasures both charge \(2-b\), assign the appropriate fraction of that singleton to \(F\); the semicircle integrals stay fixed and the pointwise upper on \(F\) persists. This includes \(p=0\).

## A joint Gaussian trial for the fields and their projected coordinates

[증명] Let \(H\) have the positive truncated Gaussian from the scalar optimizer, with pretruncation mean \(t/\sqrt a\), variance \(1/a\), and let \(G\) be an independent standard normal. At the actual \(v,p,h\) set
\[
 c^2=1-p(1+h^2/v)\ge0,\qquad
 Y=\sqrt p[1+h(H-m)/v]+cG .
\]
Conditional on the tagged spectral data, the aligned fields equal \(h_i^{\rm row}=m+\sqrt{nv}\,w_i\) with \(w\) uniform in the complement of the normalized all-ones vector \(u\). The normalized band projection has coordinates times \(\sqrt n\) equal to \(\sqrt p[1+h(h_i^{\rm row}-m)/v]\) plus a residual of norm \(c\sqrt n\) in the complement of \(u,w\). Its direction is Haar there by the stabilizer of \(u,w\). The actual projection has empirical mean \(\sqrt p\) and second moment one. Its cosine average must exceed \(c_0\) on the common event, regardless of the phases of the spin coordinates, by evenness.

[증명] The single tagged row angular probability can be bounded using independent row Gaussians \(N(m,v)\) and independent \(G_i\). Condition their sample row mean and variance, the two discarded coordinates of \(G\) divided by \(\sqrt n\), and the residual Gaussian norm divided by \(\sqrt n\), to lie in fixed small shells around \(m,v,0,0,1\). Their shell probability tends to one and the Gaussian factorization gives the desired two conditioned unit directions independently of those shell variables. On the shells the raw and orthogonalized cosine means differ by \(o_\epsilon(1)\) by Lipschitz continuity and an RMS bound. The raw projected mean and second moment similarly differ by \(o_\epsilon(1)\) by Cauchy-Schwarz. Row cutoffs change by \(o_\epsilon(1)\) because the row recentering is an increasing common affine map. Change the independent row law on these shells to the optimizer's truncated Gaussian \(H\) with the slightly enlarged allowed half-line. Its likelihood ratio depends only on the two row shell moments. Subtracting \(I_v\) from this row bound gives the scalar supporting-plane upper at the actual \(v\); no assertion that \(H\) itself has variance \(v\) is used. The parameters of the row trial below are evaluated at the limiting zero margin and exact shell target, with arbitrarily small slack for open neighborhoods. [Supporting-plane rate](../spectral/PROOF.md) · [Frame derivation](../direction-audit/PROOF.md)

[증명] In particular, at any \(p>0\), an additional conditional loss is available using \(T\ge0,\ g,\ell\) from a finite trial set. Define
\[
 K_R(v,p,h)\ \ge\ T(c_0-M_k)-\log N
       -\left((1+M_{2k})/2-M_k^2\right)(e^{2T}-1-2T)/4 ,
\]
where \(N=E\exp(g(Y^2-1)+\ell(Y-\sqrt p))\) and \(M_j\) is the expectation of \(\cos(jY)\) under that normalized exponential tilt of \((H,G)\). Here \(K_R\) denotes the extra rate; one can take the maximum of zero and the listed trial lower bounds. The two multipliers use the empirical projection norm and mean on their actual shells, so undoing them has zero limiting cost. The formula follows by Chernoff and the bounded cosine inequality used above. The spectral loss \(K_B\) and row loss \(K_R\) add, because the latter bound is conditional on fixed spectral submeasures. The code uses \(T=.01,.02,.03,.05,.08\), each with \((g,\ell)=(0,0)\) or \((.15T,.31T)\). At \(p=0\) the spectral inequality alone suffices; the certificate includes that edge.

[증명] The factors in this test require only a bivariate Gaussian calculation. Prior to imposing \(H\ge0\), let \(\mu_Y,V_Y,C\) denote the mean and variance of \(Y\) and its covariance with \(H\). The positive-half-line probability is \(\Phi(t)\). Write \(D=1-2gV_Y,\ L=\ell+2g\mu_Y\); all candidates have \(D>0\) on physical parameters. Under the untruncated Gaussian tilt,
\[
 \mu'_Y=\mu_Y+V_YL/D,\quad V'_Y=V_Y/D,\quad
 \mu'_H=t/\sqrt a+CL/D,\quad V'_H=1/a+2g C^2/D,\quad C'=C/D .
\]
Set \(s_H=\mu'_H/\sqrt{V'_H}\). Normalization and a conditional Gaussian Fourier transform give
\[
 \log N=-g+\ell(\mu_Y-\sqrt p)+g\mu_Y^2-\tfrac12\log D+
     V_YL^2/(2D)+\log(\Phi(s_H)/\Phi(t)),
\quad
 M_j=\Re\!\left[e^{ij\mu'_Y-j^2V'_Y/2}
   \Phi(s_H+ijC'/\sqrt{V'_H})/\Phi(s_H)\right].
\]
The separate quadrature implementation conditions on the real value of \(H\) and integrates the real cosine moments, bypassing the complex normal CDF.

## Combining the scalar and band bounds

[증명] For \(f(x)=(\log(1+x)-x+x^2/2)/2\), the scalar supporting field tilt loses at least the difference from its supporting line at \(u_*\) of \(f((v/d-1)_+)\) on \(v\le2d\). In the displayed working variance interval use the elementary lower bound
\[
 L_v=\tfrac14(1-\min(v/d,v_*/d)^{-2})((v-v_*)/d)^2 .
\]
Outside this interval use monotonicity of the supporting-line gap away from \(u_*\) and its endpoint bounds. For \(v\ge2d\), \(\Sigma-f(1)\) already excludes the target value. Over the remaining physical domain the conditional exponent is at most \(U-L_v-K_B-K_R\). A weak compactness argument for the two submeasures, finite Dirichlet partitions for the spectral-rate upper, and neighborhoods on which the fixed Gaussian trials give strict upper bounds transfer this comparison to finite systems. In particular an interval tile can be closed in \(p,h,v\) without assuming that \(\nu\) has no cut atom. The conditional parameters can be restricted to \(p>0\) on tiles needing a row trial. The remaining extremal tiles need only the spectral loss.

[증명] Intersect the common test with the usual empirical-spectrum and spectral-extremes typical event, sum over the tagged spins and use Markov there. The event has probability tending to one. A vanishing diagonal augmentation error and small negative row-margin tolerance transfer the result from the full GOE to the hollow matrix on open energy windows. Fluctuations of the external moments are removed after the disorder-size limit. All thresholds are for depth .75.

## Reproduction and controls

[구간산술 인증] The outer variance cuts are .62 and .705. On the remaining rectangular domain \(p\in[0,1]\), \(h\in[.495,.5]\), [verify.py](verify.py) bounds each analytic loss in Arb arithmetic on closed boxes. A box outside \(p(1+h^2/v)\le1\) is discarded only after its lower endpoint proves this inequality impossible. The others are accepted by a strictly positive lower margin over .00025. The 123,618 leaves tile rational volume \(17/40000\), with 247,235 total tree nodes. The number of leaves, total volume and final bound each have assertions. For the mutation with claimed decrement .00029, evaluating the same loss at \(v=.6533,p=.3301,h=.5\) gives .000267426898119968 to the shown precision and the inequality fails. This control checks the estimator and does not claim a physical counterexample to a larger decrement from another test. The previous .00022 run at .75 is retained in [verify.log](verify.log).

[수치만] [replay.py](replay.py) obtains the marginal saddle and the conditional trigonometric trial moments by independent real quadratures. It integrates a real Gaussian conditional on its field and independently evaluates the spectral-series remainder as a real integral. It finds a minimum .0002674023229 at the top band mean \(h=.5\), and reproduces the shifted-threshold witness within \(3\cdot10^{-13}\). The directed cover supplies the global certificate.

    python -B verify.py
    python -B replay.py

The directed calculation needs python-flint. The separate quadrature needs NumPy and SciPy. The floating exploration scripts [explore.py](explore.py), [score.py](score.py), [refined.py](refined.py), [tilt.py](tilt.py) and [final_trial.py](final_trial.py) successively compare simple cosine tails, variance-aware tails, a spherical net using the second derivative, Gaussian angular tilts, and candidate band widths. None is needed by either verifier.

## Depth .74

[구간산술 인증] The same bounds at \(m=1.48,d=.52\) give
\[
 \overline s(.74)\le U(.74)-.00013 < .055272744885076.
\]
The band width is .003 and the required cosine average is .1238. The common-net radius, cosine tilt, and squared-norm tilt are respectively .0135, .0316, and -.00873. Their common bad-event exponent is below \(-1.59\cdot10^{-6}\). Use the same spectral and row trial lists and variance interval. The band-mean shift now ranges from .517 to .52. On this range the 23,216 leaves of the directed cover occupy exactly \(51/200000\) volume. At \((v,p,h)=(.6621,.29336,.52)\) the same estimator gives .00014585947905, failing the mutated .00017 threshold. [Directed calculation](upper74.log)

[수치만] Independent real quadrature gives .00014585947905264 at this witness, and an optimized sample minimum .00014585089936. [Real quadrature output](replay74.log)

    python -B verify.py .74
    python -B replay.py .74

The [fourth-order audit](QUARTIC-AUDIT.md) checks the accompanying near-critical exponent statement, which uses a band width tending to zero with energy.
