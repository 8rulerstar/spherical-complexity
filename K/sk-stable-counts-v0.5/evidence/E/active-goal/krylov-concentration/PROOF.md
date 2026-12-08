# Finite-size concentration of the canonical pair moments

[증명] Fix \(Q<1\) and a compact set of \((b,\ell,g)\) with \(g\le0\). Parameters can depend on the attainable overlap \(|q|\le Q\). Against the disorder law for a fixed ordered pair of configurations \(x,y\), use the canonical weight
\[
 \prod_{i=1}^n {\bf1}_{X_i,Y_i\ge b}
        \exp\{\ell(X_i+Y_i)+g(X_i^2+Y_i^2)\},
 \qquad X_i=h_i(x),\quad Y_i=h_i(y).
\]
Normalize it to a probability measure \(\mathbb P_{\rm can}\). For each agreement or disagreement block \(B\), take the block averages of \(X,Y,X^2,Y^2,XY\) and concatenate the two five-vectors into \(T\). Define \(T_*(q)\) by the independent tilted rows at the two population maximizing shifts as detailed below. For every fixed \(t_0<\infty\), constants \(C,c>0\) uniform in these parameters and all sufficiently large \(n\) give
\[
 \mathbb P_{\rm can}\{\|T-T_*(q)\|_\infty\ge t\}
       \le C\exp(-cnt^2),\qquad 0\le t\le t_0.                 \tag{1}
\]
This applies to the full GOE with independent diagonal \(N(0,2/n)\) and to the zero-diagonal ensemble. The expected canonical ordered-pair count at overlap \(q\), restricted to this deviation, is at most \(C n^{-1/2}\exp(nF(q)-cnt^2)\), with \(F\) the uncentered canonical pair pressure.

## Each whole block admits a bounded change of probability

[증명] Write \(k_B=nw_B,\ w_B=(1\pm q)/2\). Gauge the spins so the two aligned fields in each block are \(U_i+C_i,U_i-C_i\). The internal edge sums have representation \(U_i=z_B+\sigma_B G_i\), with independent \(z_B\sim N(0,1/n)\) and independent standard \(G_i\). Here \(\sigma_B^2=w_B\) in full GOE and \(w_B-2/n\) with zero diagonal. The cross sums on the two sides of the rectangular Gaussian bond array have the same total \(L\sim N(0,s_n^2)\), \(s_n^2=k_+k_-/n\). In each block their marginal law consists of independent \(N(0,1-w_B)\) variables. Given \(L\), the block cross vectors are independent bridges, since the cross covariance between a row sum and a column sum is \(1/n\) and subtracting their regression on \(L\) gives zero. All internal variables are independent of the cross bonds. [Pair decomposition, Lemma 2.1](../../paper-addendum/sk-stable-counts.tex)

[증명] At fixed shifts let \(W_B(U,C)={\bf1}_{U\ge b+|C|}\exp(2\ell U+2gU^2+2gC^2)\); put \(I_B(z_B)=E W_B\) for a single independent row. Let \(Q_{B,z}\) denote the normalized one-row tilt by \(W_B\) and \(A_B(L)=E[\prod_{i\in B}W_B(U_i,C_i)\mid L]\) under the original conditional bridge. Its integral against the density \(\phi_s\) of \(L\) equals \(I_B^{k_B}\). Writing \(C_i=L/k_B+D_i\) with \(D\) Gaussian on the fixed zero-sum subspace, Prékopa's theorem on the free coordinates shows \(A_B\) is log-concave in \(L\). It is even since the row weight and the centered bridge are even in \(C\). Thus it decreases in \(|L|\). The fixed-shift joint mass \(D(z)=E_L[A_+(L)A_-(L)]\) satisfies
\[
 D(z)\ge I_+^{k_+} I_-^{k_-}.
\]
Indeed for two independent copies of \(|L|\) the product of the two function differences is nonnegative. [Prékopa, Theorem 6](https://rutcor.rutgers.edu/Prekopa/pdf/SCIENT2.pdf)

[증명] Uniformly for the shifts in any fixed compact, \(A_B(0)\le C_0 I_B^{k_B}\). To see this, the density of \(\sum_{i\in B}C_i\) for independent rows from \(Q_{B,z}\) is \(\phi_s(L)A_B(L)/I_B^{k_B}\). The single-row cross marginal is even and log-concave. Its variance is bounded below uniformly: the joint row density has a positive uniform lower bound on two fixed small rectangles strictly inside \(U>b+|C|\), with separated cross coordinates of opposite signs; the normalizers are uniformly bounded above. The sum density \(f\) is even and log-concave, with variance at least \(c_0 k_B\). For such a density, if \(M=f(0)\) and \(a>0\) is the level \(f(a)=M/e\), normalization gives \(a\le e/(2M)\). On \(|u|\ge a\), log-concavity gives \(f(u)\le M e^{-|u|/a}\), and integration over the center and tails gives \(\operatorname{Var}(f)\le C_1/M^2\). Consequently \(f(0)\le C_2/\sqrt{k_B}\). Division by \(\phi_s(0)\asymp k_B^{-1/2}\) proves the assertion.

[증명] For any event \(E_B\) measurable with respect to all \(U_i,C_i\) of one entire block, integrate out the other block conditional on the shared \(L\). The conditional probability under the normalized pair satisfies
\[
 \mathbb P_{\rm can}(E_B\mid z)
  =\frac{I_B^{k_B}}{D(z)}
       E_{Q_{B,z}^{\otimes k_B}}
       [\,{\bf1}_{E_B} A_{\bar B}(\textstyle\sum C_i)\,]
  \le C_0 Q_{B,z}^{\otimes k_B}(E_B).                         \tag{2}
\]
This includes observables such as \(XY=U^2-C^2\), as well as the asymmetric \(X^2,Y^2\). No comparison of the joint law of the two blocks to a product is required. The true joint law has their shared-total constraint.

## Independent-row estimates and the two shifts

[증명] On each compact shift set the independent rows have a uniform exponential square moment \(E_{Q_{B,z}}\exp(\epsilon (U^2+C^2))\le M_0\) for some \(\epsilon>0\): remove the nonpositive quadratic in the original weight, bound the linear term with a Gaussian square, and use the positive uniform lower bound on \(I_B\) from one fixed interior rectangle. Thus for any of the five centered scores \(Z\), \(E\exp(a|Z|)\le M_1\) uniformly for some \(a>0\). The inequality \(e^x\le1+x+x^2e^{|x|}/2\) gives \(\log E e^{\theta Z}\le M_2\theta^2\) for \(|\theta|\le a/2\). For any \(t\le t_0\) use \(\theta=t\min(1/(2M_2),a/(2t_0))\) with either sign. This bounds either tail of its independent block average by \(\exp(-c k_B t^2)\). Equation (2) and a union bound give the same estimate up to a constant about the ten blockwise one-row means, conditional on compact shifts.

[증명] Let
\[
 f_n(z)=-\tfrac12(z_+^2+z_-^2)+\sum_B w_B\log I_B(z_B),\qquad z_n^*=\arg\max f_n .
\]
The limiting objective uses \(\sigma_B^2=w_B\) and defines \(z^*\). Both objectives are strongly concave with modulus one, by marginal log-concavity in \(z\) of \(I_B\). Their maximizers stay in a fixed compact, since \(I_B(z_B)\le\exp(C_1+C_2|z_B|)\) by dropping the indicators and the quadratic factors and \(f_n(0)\ge-C_3\). On shift compacts, the density of \(z\), before normalization, is between \((n/2\pi)e^{n f_n(z)}\) and a constant times that density. This follows from the preceding two-sided bounds on \(D(z)\).

[증명] On a fixed neighborhood of all saddles the Hessian of \(f_n\) is uniformly bounded, by differentiating the Gaussian internal-coordinate density under the integral. Integrating the lower comparison on a ball of radius \(1/\sqrt n\) about \(z_n^*\) gives total mass at least \(c e^{nf_n(z_n^*)}\). Within a large compact the upper comparison and the curvature bound give a normalized shift tail at distance \(s\) of at most \(C \int_{\|u\|\ge s}n e^{-n\|u\|^2/2}du=C' e^{-ns^2/2}\). Outside this compact drop the gates and the negative quadratic from the actual, possibly singular bridge measure: \(\prod W\le\exp(2\ell\sum U_i)\). Independent conditional internal Gaussians give an upper bound \((n/2\pi)\exp(n[-\|z\|^2/2+C_4+C_5\|z\|])\) on the true unnormalized shift density. Taking the compact sufficiently large makes the relative mass \(O(e^{-dn})\) for a fixed \(d>0\). Together these give the shift tail with uniform constants for all \(0\le s\le s_0\), any fixed \(s_0<\infty\).

[증명] The one-row averages are uniformly Lipschitz in compact shifts and smooth in \(\sigma_B^2\). This follows by keeping the \((U,C)\) integration domain fixed and differentiating the Gaussian density, with the same envelope used above. The shift gradients of the finite and limiting objectives differ by \(O(n^{-1})\) on compacts, so strong concavity implies \(\|z_n^*-z^*\|=O(n^{-1})\). In full GOE they agree exactly. Define \(T_*(q)\) to consist of the ten expectations at \(z^*\) with the limiting variances. The conditional population vector differs from \(T_*(q)\) by at most \(L\|z-z_n^*\|+C/n\) on the compact. Split into a shift deviation of order \(t/(4(1+L))\) and conditional empirical deviations of order \(t/2\). The two tail estimates prove (1) for \(t\ge4C/n\); for smaller \(t\) enlarge the constant. Similarly \(n|f_n(z_n^*)-f(z^*)|=O(1)\). Multiplication by \(2^n\binom n{k_+}\), with its \(n^{-1/2}\) Stirling prefactor uniform in the given overlap range, proves the stated bound on the expected count. In particular the baseline factor remains \(O(1)\) times the unperturbed Laplace estimate.

## Exponentiating a small perturbation on a moment neighborhood

[증명] Write \(V=\|T-T_*\|_\infty\). On \(V\le t_0\), suppose a conditional excess exponent is at most \(B(q)+h(q)V+\delta V^2\). If \(\delta\le c/4\), (1) yields
\[
 E_{\rm can}\!\left[{\bf1}_{V\le t_0}
 \exp\{n(B(q)+h(q)V+\delta V^2)\}\right]
 \le C'\exp\{n B(q)+n |h(q)|^2/c\}.
\]
Indeed use \(|h|V\le |h|^2/c+(c/4)V^2\) and integrate the survival estimate to get \(E\exp[(cn/2)\min(V,t_0)^2]\le1+C\). The complementary event's unweighted probability is \(O(e^{-cnt_0^2})\); applying the estimate to an unbounded exponential there requires a separate growth or truncation bound. In an application with an absolute excess \(O(|a|)\) on a larger fixed one-field moment gate, choose \(|a|\) sufficiently small compared to \(ct_0^2\). The statement above concerns canonical pair moments and does not use a distributional assumption about the conditional Rayleigh tilt.


[증명] For the doubly tilted full-GOE Rayleigh weight on an ordinary fixed second-moment gate, the preceding complement bound follows directly. Let \(u,v\) be the two unit spin directions, \(\Pi\) the orthogonal projection onto their span, and \(|u^Tv|\le Q<1\). Then \(\|A\Pi\|^2\le (\|Au\|^2+\|Av\|^2)/(1-Q)\) by the smallest singular value of the two-column spin matrix. Both squared norms are fixed-gate bounded. The conditional mean given \(Au,Av\) is \(A\Pi+\Pi A-\Pi A\Pi\), of norm at most \(3\|A\Pi\|\), and the remaining block is an independent GOE on the orthogonal complement. Two unit Rayleigh quotients of this block have sum of variance at most \(8/n\) by Cauchy-Schwarz and the single direction variance \(2/n\). Therefore the conditional exponential weight of the pair, including its deterministic normalization, is at most \(\exp[nC(|a|+a^2)]\) on the gate. Choose \(|a|\) small at fixed \(t_0\) to absorb the complementary event in (1).
