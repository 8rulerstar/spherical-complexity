# A conditional norm in addition to the Rayleigh statistic

[증명] Fix the four one-spin moments at mean \(m\), variance \(v>0\), the Rayleigh value \(a=w^\top A w\), and \(t=\|(I-uu^\top-ww^\top)Aw\|^2>0\) in successively narrow windows. Conditioned on \(Au\), the Rayleigh coordinate and the residual are an independent \(N(0,2/n)\) and \(n-2\) independent \(N(0,1/n)\) entries. Relative to the ungated one-state exponent the cost of the two gates is \(a^2/4+(t-1-\log t)/2\). For two states the following conditional upper still involves only the original signed moments \(A_0,C\) and overlap \(q\), besides the two single-state targets. [Raw row exponents](../deep-center/GAUSSIAN.md)

[증명] With \(s=\pm1,\ \tilde u_s=(u_1+s u_2)/\sqrt{2(1+s q)},\ \tilde w_s=(w_1+s w_2)/\sqrt2\) set
\[
 \alpha_s=s A_0/\sqrt{1+s q},\ R_s=1+s C-\alpha_s^2,\ b_s=\sqrt{v/(1+s q)},\
 M_s=m+b_s\alpha_s,\ B_s=\alpha_sM_s+b_s R_s,\ D_s=\alpha_s b_s .
\]
The projected \(\tilde w_s\) are \(\sqrt{R_s}z_s\) for orthonormal directions \(z_s\) outside both spins, by the equality of corresponding one-body moments and the shared cross sum. Also \(A\tilde u_s=M_s\tilde u_s+b_s\sqrt{R_s}z_s\). Given these fields the complementary matrix is independent GOE. With \(L_{sr}=z_s^\top A z_r\) and \(V_s\) the squared norm of the column outside the two spins and the two \(z\)'s,
\[
 \tilde w_s^\top A\tilde w_s=d_s+R_s L_{ss},\quad d_s=\alpha_s^2 M_s+2D_s R_s,
 \quad
 \|A\tilde w_s\|^2=B_s^2+R_s(D_s+L_{ss})^2+R_s L_{s,-s}^2+R_s V_s .
\]
The independent diagonal variables have variance \(2/n\), the off-diagonal \(1/n\), and \(V_s\sim \chi^2_{n-4}/n\) independently. Their sums over \(s\) are precisely the sums of the original two Rayleigh values and squared lengths respectively. The desired squared length of each physical column \(Aw_i\) is \(v+a^2+t\). Use continuous limits for a vanishing residual channel or the same formulas on a completed orthonormal frame.

[증명] Exponentiate the two summed constraints at rate \(n\lambda,n\eta\). For \(1-4\eta R_s>0\) for both signs, the off-diagonal Gaussian factor has zero per-site log cost and is finite, and the diagonal and norm integrals yield the conditional upper
\[
 \inf_{\lambda,\eta}\left\{-2\lambda a-2\eta(v+a^2+t)+
 \sum_s\left[\lambda d_s+\eta(B_s^2+D_s^2R_s)-\tfrac12\log(1-2\eta R_s)
       +\frac{R_s^2(\lambda+2\eta D_s)^2}{1-4\eta R_s}\right]\right\}.
\]
Any single admissible trial gives an upper. To express the excess above twice the one-state rate add \(a^2/2+t-1-\log t\) to this number, then add \(B_0-H\) for the underlying Gaussian row count. This is an upper even when the partner norms split within small gates, since only their sum is needed. No equalities on ungated moments of the two states are imposed. At \(q=A_0=C=0\) the two gates incur their independent costs, at \(\eta=(1-1/t)/2,\lambda=a(1-4\eta)/2\). At \(\eta=0,t=1\) minimization over \(\lambda\) reproduces the one-Rayleigh pair formula.

[증명] For the one-Rayleigh computation its optimized quadratic coefficient factors as
\[
 \frac{v[v-(2-m)(1-a)]\,[(2+m)(1+a)-v]}{8(kh-b^2)}
\]
with \(k,h,b\) as in [the small overlap proof](../deeper-center/PROOF.md). Expand the numerator before factorization to \(\frac{v}{2}[m^2-(2-v)^2+2amv+(4-m^2)a^2]\) in the convention dividing by \(4(kh-b^2)\). Thus negative curvature has a simple variance threshold on the positive-Gram, upper-edge branch. At intermediate overlaps the full entropy comparison is needed. [Exact rational check](../deeper-gate/curvature.py)

[수치만] A finite scan at .758 through .760 finds some positive single rates and negative small-overlap branches. Several curves have a positive value on a middle overlap, and some numerical roots near agreement fail to converge. The sampled stationary values do not give a typical lower. The conditional partner calculation for the extra gate is separate. [Gate and scan](pair.py) · [Results](scout.log) · [Conditional terminal calculation](../second-tail/)
