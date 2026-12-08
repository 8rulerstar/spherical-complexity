# The response of every fixed Jacobi coordinate to a small overlap

[증명] Let \(u_1,u_2\) be unit spins with inner product \(q\). Condition on both field columns of a full GOE. In \(u_1^\perp\), set \(G=P_1^\perp A P_1^\perp\),
\[
 t=(u_2-qu_1)/\sqrt{1-q^2},\quad a_0=t^{\mathsf T}Gt,\quad
 b_0=\|(G-a_0)t\|,\quad s=(Gt-a_0t)/b_0,
 \quad w=w_1=(Au_1-m_1u_1)/\sqrt{v_1}.
\]
The compression of \(G\) to \(t^\perp\cap u_1^\perp\) is independent GOE. At the unperturbed canonical populations, let \(\alpha=\langle w,t\rangle,\ \beta=\langle w,s\rangle\). At \(m=m_c=2-v_c,\ v=v_c\), the two-block derivatives in the [one-coordinate calculation](../rayleigh/PROOF.md) give
\[
 a_0=m+O(q^2),\quad b_0=\sqrt v+O(q^2),\quad
 \alpha=\sqrt v\,q+O(q^3),\quad \beta=(v-1)q+O(q^3).
\]
Indeed \(P_{\{u_1,u_2\}}^\perp A t=\sqrt{v(q)}P_{\{u_1,u_2\}}^\perp(w_2-qw_1)/\sqrt{1-q^2}\) by symmetry of population means and variances. The projection onto \(t\) of \(w_2-qw_1\) is \(O(q^2)\), so \(j'(0)=v\) gives the asserted \(\beta\). In this argument the Gaussian row tilts may have the critical \(O(q^2)\) changes used by the quartic upper.

Let \(g=g(z)\sim 1/z\) be the semicircle transform with \(z=g+1/g\). The limiting directional resolvent of \(G\) seen from \(w\) is
\[
 F(z)=g(1-\alpha^2)+\frac{(\alpha+b_0\beta g)^2}{z-a_0-b_0^2g}.
\]
To obtain it, use the Schur complement in the \(t\)-direction. For the remaining independent GOE the resolvent between any two fixed unit vectors converges to \(g\) times their inner product. Orthogonal invariance gives this by concentration of finitely many Haar coordinates for \({\rm Im}\,z>0\); the semicircle trace limit gives the scalar \(g\). Equivalently the identity of each fixed number of Laurent coefficients follows from the Gaussian Wick moment calculation, or convergence of this finite family of spectral measures on compact spectral norm events with Gaussian tails. Consequently it also determines the finite Jacobi coordinates, given by analytic functions of a finite moment list with nonsingular Gram determinants at the semicircle law.

The \(q^2\) coefficient simplifies:
\[
 [q^2]F=v\left[-g+\frac{(1-(1-v)g)^2}{z-(2-v)-vg}\right]
 =\frac{v^2g^2}{1-g}.
\]
Use \(z-(2-v)-vg=(1-g)(1-(1-v)g)/g\). In the free Jacobi recursion each diagonal increment at site \(j\ge1\) contributes \(g^{2j}\) and each squared-off-diagonal increment from \(j\) to \(j+1\) contributes \(g^{2j+1}\). This follows by differentiating \(F_j=1/(z-d_j-\beta_j^2F_{j+1})\) at \(d_j=0,\beta_j=1,F_j=g\). All coefficients are even in \(q\). Expanding the geometric series and comparing powers proves
\[
 [q^2]d_j=[q^2](\beta_j^2-1)=v_c^2,\qquad j=1,2,\ldots
\]
for each fixed index in the limiting population conditioned on the two initial fields. These are response coefficients before introducing a joint tilt. Control of the tilted finite-size partition function is a separate requirement. [Multi-column frame estimate](../krylov-frame/) · [Sequential exposure](../krylov-chain/)

[증명] For one tagged spin the Jacobi diagonals after exposing its field are independent \(N(0,2/n)\), by orthogonal Gaussian regression successively on each normalized residual direction. At each reveal the unobserved compression remains independent GOE. This also follows from the tridiagonalization of Dumitriu and Edelman, Theorem 2.1, with the \(1/\sqrt n\) scaling used here. [Primary source](https://math.mit.edu/~edelman/publications/matrix_models.pdf#page=6)
