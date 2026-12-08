# An explicit square-root upper bound at the SK ground energy

[증명] Let \(P\) denote the limit of \(n^{-1}\max H_n\) for hollow Gaussian SK with \(H_n(x)=\sum_{i<j}g_{ij}x_ix_j/\sqrt n\), and \(p(\beta)=\lim n^{-1}\mathbb E\log\sum_x\exp(\beta H_n(x))\). For every \(\beta>0\) and \(0<e\le P\),
\[
 p(\beta)-\beta P\ \le\ \frac{\pi^2}{24\beta},\qquad
 \overline s_{\rm stable}(e)\le \overline s_{\rm all}(e)
       \le \frac{\pi}{\sqrt6}\sqrt{P-e}.
\]
The window is shrunk after taking \(n\to\infty\). These bounds concern typical exponential counts and also their normalized \(\mathbb E\log(1+Y)\). The depth \(P\) is exact in the statements. At \(e=P-10^{-6}\) the upper is below .00128255. At \(P\) the exponent is zero and the ground-state pair lies in every fixed open energy window with high probability. The estimate applies on the entire cube, including the stable states.

## Perturbing a binary partition function

Let \(L=\tfrac12\log(U/(1-U))\), with \(U\) uniform on \((0,1)\). This symmetric variable has variance \(\pi^2/12\). For two real numbers \(A,B\),
\[
 \mathbb E\max(A+L,B-L)=\log(e^A+e^B).
\]
For instance both sides have derivative in \(A\) equal to \(1/(1+e^{B-A})\) and the same limit \(B\) as \(A\to-\infty\). Repeatedly use this identity to eliminate one binary site and use convexity of the maximum to move each expectation outside a preceding maximum. Equivalently perform induction in the number of spins, applying \(\max(a+\mathbb EX,b+\mathbb EY)\le\mathbb E\max(a+X,b+Y)\) with the same residual noises for the two branches. For iid \(L_i\) this yields, for arbitrary \(F\),
\[
 \log\sum_{x\in\{\pm1\}^n}e^{F(x)}
   \le \mathbb E_L\max_x\left(F(x)+\sum_i L_i x_i\right).
\]
The scalar variance follows by differentiating \(\mathbb E e^{sL}=\Gamma(1+s/2)\Gamma(1-s/2)=(\pi s/2)/\sin(\pi s/2)\) at zero. The binary version is also the per-variable Gumbel upper. [Hazan and Jaakkola, Corollary 1](https://arxiv.org/pdf/1206.6410) 

## A zero-field Parisi trial valid for random fields

Use the zero-temperature Parisi PDE with terminal \(|x|\), covariance \(\xi(t)=t^2/2\), and let \(\gamma_*\) minimize the functional in zero external field. For \(\Phi=\Phi_{\gamma_*}\) put \(Q(x)=\Phi(0,x)\). For any independent iid external field \(h_i\) with finite second moment, its asymptotic maximum per site is at most
\[
 P+\mathbb E[Q(h)-Q(0)] .
\]
This is the trial \(\gamma_*\) in the external-field ground-state variational principle. The functional averages \(Q(h)\) over the actual distribution. The Hamiltonian there and its hollow version can be matched by adding a spin-independent centered Gaussian of bounded variance. The expected maximum has the same limit (Gaussian and external-field second moments give uniform integrability). One may truncate \(h\), then use \(n^{-1}\sum_i|h_i-h_i^{\rm trunc}|\) to remove the truncation. [Sellke, Theorem 1 and equation (1.2)](https://arxiv.org/pdf/2105.03506#page=4) · [Auffinger and Chen, Theorem 1](https://arxiv.org/pdf/1606.05335)

We claim \(Q(x)-Q(0)\le x^2/2\) at every \(x\). The following two details ensure the constant.

1. Let \(q_0\) be the smallest support point of the measure of \(\gamma_*\). The support is nonempty by Chen, Handschy and Lerman, Theorem 6. If \(q_0>0\), the Parisi diffusion up to \(q_0\) has zero drift. The two conditions in their Proposition 3 give
\[
 \mathbb E[\Phi_x(q_0,\sqrt{q_0}Z)^2]=q_0,\qquad
 \mathbb E[\Phi_{xx}(q_0,\sqrt{q_0}Z)^2]\le1 .
\]
The derivative in the initial field is odd and bounded by one. It has positive variance by the displayed equality. Strict Gaussian Poincaré for a nonaffine function gives variance strictly less than \(q_0\mathbb E[\Phi_{xx}^2]\), a contradiction. Strictness follows by the Gaussian Hermite expansion, since a nonconstant bounded function cannot be affine. Hence \(q_0=0\), and Proposition 3 at zero gives \(Q''(0)\le1\), using convexity. [Chen, Handschy and Lerman, Theorem 6, Proposition 3 and equations (34),(35)](https://arxiv.org/pdf/1609.04368#page=14)

2. For any admissible \(\gamma\), \(x\mapsto\partial_x\Phi_\gamma(t,x)\) is concave on \(x\ge0\) for \(t<1\). To verify the sign, approximate \(|x|\) by \(\eta^{-1}\log(2\cosh(\eta x))\) and use bounded step \(\gamma\). In time measured backwards from the terminal data, \(u=\Phi_x\) solves \(u_s=u_{xx}/2+\gamma u u_x\). Its curvature \(w=u_{xx}\) solves the linear equation
\[
 w_s=w_{xx}/2+\gamma u w_x+3\gamma u_x w.
\]
The initial \(w\) is nonpositive on \(x\ge0\), and its boundary value at zero vanishes by oddness. On each constant-coefficient time interval the Hopf-Cole or heat formula gives bounded spatial derivatives for the smooth starting data. The linear maximum principle, multiplying by a decreasing exponential to handle the bounded potential, preserves \(w\le0\) on the half-line. Equivalently apply the stopped diffusion representation and let its outer boundary go to infinity. The comparison principle bounds the error from the terminal smoothing by \(\log(2)/\eta\), uniformly. Increasing \(\eta\) and approximating \(\gamma_*\) in \(L^1\) gives locally uniform convergence of the potentials by Proposition 2(i). Distributional third derivatives retain their nonpositive sign on \(x>0\); Proposition 2(ii) gives smooth spatial derivatives of the limit. Thus \(Q''(x)\le Q''(0)\) for \(x\ge0\); symmetry and \(Q'(0)=0\) give the claimed bound for both signs. [Chen, Handschy and Lerman, Proposition 2](https://arxiv.org/pdf/1609.04368#page=9)

Apply the binary perturbation inequality to \(F=\beta H_n\) and use the trial with \(h=L/\beta\). This gives \(p(\beta)/\beta\le P+\mathbb E L^2/(2\beta^2)\). Every spin in the \(e\)-window of radius \(r\) has Gibbs weight at least \(e^{n\beta(e-r)}\). The normalized log partition function concentrates by its Gaussian Lipschitz bound. Taking \(n\to\infty\), then \(r\downarrow0\), yields the count upper \(\beta(P-e)+\pi^2/(24\beta)\) in probability. The same holds in expectation for the bounded normalized log count. Choose \(\beta=\pi/\sqrt{24(P-e)}\) when \(e<P\); send \(\beta\to\infty\) at \(P\).

[증명] The explicit coefficient concerns an upper on the shell. It gives no matching power for the stable subset. The earlier packing estimate has a binary entropy term and gives an upper below .0051 at the same relative depth \(P-10^{-6}\). [Packing comparison](../../../C/packing.md)

[구간산술 인증] The analytic constant was enclosed with Arb, and the logistic variance was checked by a separate alternating-series enclosure and numerical integration. Direct two-spin expectations also reject an insufficient random-field strength. [Verifier](check.py) · [Output](check.log) · [Separate proof review](AUDIT.md)
