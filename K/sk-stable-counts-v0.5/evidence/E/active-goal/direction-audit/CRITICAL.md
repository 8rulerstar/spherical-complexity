# Coordinate constraints near the critical depth

[증명] Let \(D=V(e)-(2-2e)>0\), with the notation of the [angular upper functional](../spectral/PROOF.md). There are \(c,D_0>0\) such that
\[
 \overline s(e)\le U(e)-cD^4,\qquad 0<D<D_0 .
\]
The upper applies both to the local typical upper exponent and to the mean of the normalized logarithm in the successive window limits. A necessary check of the projected direction of one tagged spin gives this additional loss. The actual difference between \(U(e)\) and the quenched complexity may be larger. The two limitations at the end concern a tagged cosine comparison and its coordinate marginal.

## Uniform mismatch

[증명] Write \(m=2e,\ d=2-m,\ v_*\) for the optimizing variance, and \(p_v=(v/d-1)/(d+v/d-1)\) for the endpoint atom of the fixed-variance minimizing spectral law. From the scalar saddle, \(v_*=V(e)+O(D^2)\), hence \(v_*-d=D+O(D^2)\). Begin with \(|v-v_*|\le \eta D\) with a small fixed \(\eta>0\). Then \(p_v\asymp D\) and \(r=m-v/d\) stays strictly inside \((-1,1)\). Write \(\mu_v\) for the nonnegative truncated Gaussian matching \(m,v\). Its parameters depend smoothly on these moments near criticality; all fixed moments are uniformly bounded. Set \(b=D^3\) for an upper spectral band and let \(p\) be its mass for a competitive spectral measure, \(d_B\) its conditional eigenvalue mean minus \(m\). In the limit \(d-b\le d_B\le d\).

[증명] Take \(H\sim\mu_v\), \(T=1+d_B(H-m)/v,\ s_2=E T^2=1+d_B^2/v\). For spectral mass \(p\) the predicted cosine at frequency \(k=2\), less its standard normal value, is
\[
 Q=e^{-k^2/2}\{e^{k^2 p s_2/2}E\cos(k\sqrt p\,T)-1\}
 =e^{-k^2/2}\frac{k^4p^2}{24}
      \{E T^4-3s_2^2\}+O(p^3).
\]
The uniform remainder follows by Taylor's theorem and a uniform sixth moment. At the critical law \(T=1+H-m_c\). The fourth excess \(ET^4-3s_2^2\) lies strictly below \(-.84096\), so \(Q\le-c_1D^2\) whenever \(c_2D\le p\le C_2D\) through the small slab. At \(v=v_*\) in the zero-width band limit one has \(p=D/v_c^2+O(D^2)\). The signed cosine divided by \((e-e_c)^2\) tends to \(-3.44966067518\ldots\). This statistic is dimensionless and differs from a rate penalty. [Directed critical moments](critical.log)

## Band mass and costs

[증명] Outside the variance slab the tangent bound already incurs a loss at least \(cD^3\). For \(v\le2d\), the Bregman remainder of the convex spectral cost \(f((v/d-1)_+)\) suffices. On the two intervals from \(v_*\) to \(v_*\pm\eta D\) its unscaled curvature \(f''(u)=(1-(1+u)^{-2})/2\) is at least \(cD\), so convexity gives the lower loss throughout the complement. For \(v\ge2d\) the fixed \(f(1)\) bound suffices since the optimized cost tends to zero.

[증명] In the slab use \(P_v(x)=(2-x)(1+r^2-rx)/d\) and the complement statistic \(F=\mathbf1_{B^c}/P_v\) from the [reverse-entropy test](SHARPEN.md). The unnormalized integral of the reference regular part on the band is \(O(\sqrt b)\) and \(A=d/(1-|r|)^2\) is uniformly bounded. For \(\mu=P_v\nu\), if \(|E_\mu F-E_\sigma F|\ge c_3D\), choose \(\theta=c_4 b\) with \(\theta A/b<1/2\). The extra spectral entropy is at least
\[
 \tfrac12\{\theta c_3D-C\theta^2/\sqrt b\}
 \ \ge\ c_5 D^4
\]
for sufficiently small \(D\), since \(bD=D^4\) and \(b^{3/2}=D^{9/2}\). In the other case \(p\) lies within \(c_3D+O(D^{3/2})\) of \(p_v\). Take \(c_3\) sufficiently small so the uniform cosine mismatch applies. A possible atom at the band's lower endpoint is handled by separately passing to weak limits of the inside and outside submeasures as in the finite-depth direction test.

[증명] Use a common cosine tolerance \(t=c_6D^2\), with \(c_6\) less than a fixed fraction of the uniform mismatch. In a single Haar direction the probability of exceeding this tolerance is at most \(\exp(-c_7nt^2)\) up to a constant, by the Gaussian-coordinate bound and norm concentration. A spherical net in the band of radius proportional to \(t\) costs \(O(b^{3/2}\log(1/t))=o(D^4)\) per site. Thus the required common direction test holds with probability tending to one at each fixed small \(D\). For the tagged projection, conditional on the two scalar moments and its spectral weights, the matching truncated product row law gives the row cosine and the conditional Gaussian residual gives its damping factor. Deviations larger than a fixed fraction of the mismatch incur a cost at least \(c_8D^4\) by the same bounded-variable and Gaussian projection estimates. In this step use \(\mu_v\) for the actual variance being tested. Its angular shell exponent minus the minimum spectral entropy is at most \(U(e)-\log 2\), so subtracting either loss is valid. All row and spectral parameters can be localized in a finite cover at each fixed \(D\), using strict inequalities and the original order of limits. The two-state projections or an assertion of independent spin counts are unnecessary. Combining the losses proves the stated upper. [Conditional direction and compactness](../directions/PROOF.md) · [Probability transfer](PROOF.md)

## Information supplied by choosing a cosine or a quantile

[증명] At the optimal fixed-variance spectrum with \(b=D^3,\ v=v_*\), the cost needed to pass the single tagged cosine at frequency 2 is at most \(C D^4\), conditional on a typical matched row law. This is a bound on this particular tagged requirement alone. To verify it, retain the matching band parameters, so \(p\asymp D\), \(c_B=(1-p s_2)^{1/2}\to1\). For independent standard normals in the residual, replace each one by a variable with density proportional to \(e^{\theta\cos(2g)}\) relative to the normal, then divide it by its own standard deviation. The resulting law \(G_\theta\) is centered, even and has variance one. At \(\theta=0,c_B=1\), the derivative of \(E\cos(2c_B G_\theta)\) with respect to \(\theta\) is
\[
 \operatorname{Var}(\cos(2G))
 -\tfrac12\operatorname{Cov}(\cos(2G),G^2)^2
 =.3353269813\ldots >0 .
\]
The covariance term arises on differentiating the variance normalization and integrating by parts. The derivative stays strictly positive for \(c_B\) near one. Since \(E_{\mu_v}\cos(2\sqrt p\,T)\to1\), a value \(\theta=O(D^2)\) makes the two-factor cosine exactly \(e^{-2}\). The relative entropy of the standardized smooth density against the normal is \(O(\theta^2)\), by twice differentiating the entropy under Gaussian domination near zero. For typical fixed row sequences the independent tilted residual coordinates obey a bounded-variance law of large numbers for the cosine average; their two scalar projections have bounded mean square, and their norm divided by \(\sqrt n\) tends to one. Projection and normalization therefore leave the limit intact. The product likelihood ratio under this tilted law concentrates at its relative entropy per site. It follows that the tagged event has lower probability at least \(\exp[-n(CD^4+o(1))]\) conditional on these matched data. This construction imposes no upper bound on the cost of tests on the entire common subspace.

[증명] The same scale appears as an information bound on even functions of a single coordinate, including arbitrary thresholds or a frequency varying with depth. Introduce an independent random sign \(S\) and put \(Y=ST/\sqrt{s_2}\). Write \(\phi\) for standard normal measure. The symmetrized predicted coordinate has the law of \(X=\rho Y+\sqrt{1-\rho^2}Z\) for \(\rho^2=p s_2\), standard normal \(Z\) independent of \(Y\). Near the saddle \(E Y^2=1\) and \(f_Y=d{\cal L}(Y)/d\phi\) has bounded \(L^2(\phi)\) norm uniformly: it is a mixture of two translated one-sided Gaussian densities whose underlying variance tends to \(1/(1+v_c)<1\). Thus the Hermite expansion of \(f_Y-1\) starts at degree four, by evenness and variance matching. The Ornstein-Uhlenbeck semigroup with correlation \(\rho\) yields \(f_X\) and contracts its \(j\)-th Hermite component by \(\rho^j\). Consequently \(\|f_X-1\|_2\le C\rho^4\) and \(D(f_X\phi\Vert\phi)=O(\rho^8)\). For the reverse direction, Gaussian hypercontractivity gives \(\|f_X-1\|_4\le\|P_{\sqrt3\rho}(f_Y-1)\|_2\le C\rho^4\) for small \(\rho\), where \(P_\lambda\) uses correlation \(\lambda\). Jensen applied to the one-dimensional Gaussian-mixture density with \(E Y=0,\ E Y^2=1\) gives \(f_X(x)\ge c\exp[-C\rho^2(1+x^2)]\). Hence \(\|1/f_X\|_2\) is uniformly bounded and
\[
 D(\phi\Vert f_X\phi)\le \int (f_X-1)^2/f_X\,d\phi\le C\rho^8 .
\]
The cosine mismatch and Pinsker bound each relative entropy below by \(c p^4\) in the near-optimal band. In particular any quantile statistic of the marginal absolute coordinate, even the full absolute-coordinate distribution, has at most order \(D^4\) relative entropy in either direction by data processing. This conclusion does not quantify joint information among several eigenvectors or determine the cubic coefficient of the actual complexity. [Gaussian hypercontractivity proof](../../sources/sk-stable-counts-v0.3.3.tex)

[구간산술 인증] The truncated-normal moment recurrence \(\mu_j=t\mu_{j-1}+(j-1)\mu_{j-2}\) at criticality verifies the sign and limiting coefficient. The cosine coefficient in magnitude exceeds 3.44966 and the same comparison fails at 3.44967. [Verifier](critical.py) · [Output](critical.log)

    python3 -B critical.py
