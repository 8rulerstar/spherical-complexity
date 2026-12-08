# Conditional Gaussian projection and central overlap coefficient

[증명] This calculation concerns the local, exchange-symmetric pressure for two equal depths and equal variances. Let \(u,t\) be distinct unit spin vectors, \(q=u^tt\), and let \(A\) be full GOE with off-diagonal variance \(1/n\). For \(y=u,t\) suppose \(m_y=y^tAy=m\) and \(v_y=\|(A-m)y\|^2=v>0\). Put \(w_y=(A-m)y/\sqrt v,\ c=w_u^tt=w_t^tu,\ j=w_u^tw_t\). Let \(P\) be the orthogonal projector onto the two-spin span. Given \(Au,At\), orthogonal Gaussian invariance leaves an independent GOE compressed to \(I-P\), and the conditional mean is \(M=AP+PA-PAP\). This follows immediately upon using an orthonormal basis adapted to the span, since the block of the Gaussian quadratic form on its orthogonal complement is independent of the exposed blocks.

[증명] Write \(h=1-q^2\). The two conditional scalar means \(w_y^tMw_y\) both equal
\[
 \mu=m c^2/h+2\sqrt v\,c(j-q)/h+2q\sqrt v\,c^3/h^2 .
\]
Indeed \(Pw_u=c(t-qu)/h,\ t^tAu=mq+\sqrt v\,c,\ w_u^tAu=\sqrt v,\ w_u^tAt=mc+\sqrt v\,j\). The common conditional diagonal variance times \(n/2\) is \((1-c^2/h)^2\); the off-diagonal times \(n/2\) is \((j+qc^2/h)^2\). Call their sum \(D_g\). At \(q=c=j=0\), \(D_g=1,\mu=0\). One column gives independent \(N(0,2/n)\) along its \(w_y\), at every realized \(v_y>0\). A hard window about \(a\) therefore costs \(a^2/4\) per single configuration in the shrinking-window limit. The two equal scalar targets give Gaussian correction \(a^2/2-(a-\mu)^2/(2D_g)\) after subtracting two single exponents whenever the covariance is positive definite. Alternatively weight by \(\exp(na\,w_y^tAw_y/2-na^2/4)\); the normalized conditional pair log factor divided by \(n\) is exactly \(a\mu+a^2(D_g-1)/2\). Both corrections have the same quadratic expansion in \(q,c,j\).

[증명] The underlying two-block entropy contraction also allows a direct check on changes of the row saddle. Let \(\nu\) be the one-field law on \([b,\infty)\), a Gaussian tilt with prescribed mean \(m=2e\), variance \(v\). In block \(s=\pm1\) set \(\pi_s=(1+sq)/2\), \(f=X-m,\ t'=Y-m\). Define \(I(q,c,j)\) as the minimum of \(\sum_s\pi_s{\cal H}(P_s\mid\nu^{\otimes2})\), over block laws with the prescribed pooled marginal means and variances for both replicas, \(E_sX=E_sY\), and
\[
 \sum_s s\pi_s E_sf=\sqrt v\,c,\qquad
 \sum_s s\pi_s E_s[f t']=vj.
\]
The equality of the two block means follows at equal depth from the common cross-block sum. Symmetrizing each row law in \(X,Y\) preserves the constraints and cannot increase the entropy. With exact moments and common-sum zero the equal-depth row variational excess, optimized over the two shift variables but conditional on \(c,j\), is
\[
 H(\pi_+)-\log2-\tfrac12\log h+
 \frac{q(vj+m\sqrt v\,c)-vq^2}{h}
 +\frac{vc^2}{4}\sum_s(1+sq)^{-2}-I(q,c,j).
\]
To derive this, compare the Gaussian density with correlation \(sq\) at shift \(e\) to the independent density at the same shift. The squared-coordinate term averages to \(-q^2(v+e^2)/h\) and the mixed term adds \(q(vj+2e\sqrt v c+qe^2)/h\). Single-site tilts cancel because both global moments are fixed. A shift increment \(\delta_s\) adds \(\delta_s(E_sX-m)-\delta_s^2\). The two exact maximizing increments are \(s\sqrt v c/[2(1+sq)]\). The finite-size proof still needs control of actual window widths and empirical fluctuations. This variational identity concerns the reference two-block row law and its established centered bridge. [Bridge derivation](../../pair/METHODS.md)

[증명] Under the product law at \(q=0\), the centered signed variables \(s(f+t')\) and \(sft'\) have variances \(2v\) and \(v^2\), covariance zero and zero covariance with all unsigned marginal statistics. The small signed tilt has a finite generating function in a neighborhood of zero by Gaussian tails. The local Legendre Hessian therefore gives \(I(0,c,j)=c^2+j^2/2+O((|c|+|j|)^3)\). One can work with the exchange-symmetric statistics \(f+t', f^2+t'^2, s(f+t'),sft'\), whose covariance is nonsingular by polynomial independence on both open quadrants. For every small fixed \(q\), \(I(q,0,0)=0\) with vanishing signed gradient. Hence there are no \(q^2,qc,qj\) terms from \(I\). For \(a=0\) the maximizing slopes are \(c/q=C=m\sqrt v/(2-v)\), \(j/q=v\), and the excess coefficient is
\[
 B_0=v[m^2-(2-v)^2]/[2(2-v)] .
\]

[증명] Expanding the normalized pair correction at \(q=c=j=0\) adds
\[
 a[mc^2+2\sqrt v\,c(j-q)]+\tfrac{a^2}{2}(j^2-2c^2).
\]
The conditional hard-window correction gives this expression as well. Put \(L=((m-2a)\sqrt v,v)^t\), and
\[
 K_a=\begin{pmatrix}2-v-2am+2a^2&-2a\sqrt v\\-2a\sqrt v&1-a^2\end{pmatrix}.
\]
It is positive definite for small \(|a|\). Maximizing the joint quadratic polynomial gives the reoptimized local \(q^2\) coefficient \(-v+\frac12L^tK_a^{-1}L\). At \(a=0\) its derivative is \(mC^2+2\sqrt v C(v-1)\); at \(m=2-v\) this is \(v^2\). The dependence of the signed slopes on \(a\) is included in the inverse matrix. Changes of unsigned field multipliers along even, calibrated paths start at order \(q^2\), and multiply zero gradients at the product.

[증명] Let \(V=V(e)\) denote the unrestricted field variance, \(d=2-m,\ D=V-d,\ \delta=v-d\). For \(e\downarrow e_c\), the quadratic coefficient is \(v_c\delta+a v_c^2+O((|D|+|\delta|+|a|)^2)\). With \(\delta=xD\), \(a=-xD/v_c-D^{3/2}\), and \(x=2v_c^2/(\kappa+2v_c^2)\), the leading residual curvature is strictly negative. Here \(\kappa=\operatorname{Var}(h^2)-\operatorname{Cov}(h^2,h)^2/v_c\) at the critical law. The local one-state lost entropy is \((D-\delta)^2/(2\kappa)+a^2/4+o(D^2)\), minimized to \(D^2/[2(\kappa+2v_c^2)]+o(D^2)\). The arithmetic check supplies the coefficient in units of \((e-e_c)^2\). Finite-size central prefactors, a strict noncentral comparison, the transfer from full GOE to hollow SK and high-probability amplification are additional inputs for a typical lower. The algebra alone does not quantify a finite energy interval of validity.

[구간산술 인증] Run \(\texttt{python -B check.py}\) with python-flint and NumPy. The coefficient check uses the positive truncated-normal moments, exact rational bracket endpoints and implicit parameter matching. A separately assembled finite-dimensional symmetric matrix checks the conditional mean, projected covariance factors and the sign of the cross term on two asymmetric choices of row vectors. Tests against strengthened constants are evaluated in the same arithmetic. [Results](check.log)
