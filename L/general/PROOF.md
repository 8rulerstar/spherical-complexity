# The contact test for a general spherical mixture

## Statement and normalization

Fix an integer \(p\ge4\). Put \(u=p(1-c)/(2c)\), \(b=1-c\), \(g=\sqrt{c/2}\), \(h=(p-2)g\), \(A=2c+pb\), \(B=2c+p(p-1)b\), \(s=pb/A\), and \(a_c=2-s\). The local lower and upper exponents \(S_-,S_+\) use \(N^{-1}\log(1+Z)\) in probability, first taking volume to infinity and then shrinking a fixed open energy window. Let \(P\) be the limiting ground depth. All assertions below are pointwise in the fixed mixture. Constants can depend on \(p,c\).

**[Proof under an explicit scalar hypothesis.]** For \(0<u<W_p\), where \(W_p\) is the positive zero of \(T_p\) in the phase section of spherical v2, let \(E_t,E_m\) denote respectively its all-critical and maximum-specific onsets. Write \(D(E)=a_0(E)-a_c\) for the displacement of the unrestricted annealed optimizer. At \(E=E_t\), mark the separate components \(y=(ga_c,E-ga_c)\). If the pair excess in (1) below is strictly negative at every nonzero overlap including its finite endpoint limit at \(+1\), then for both \(S=S_-,S_+\)
\[
 \lim_{\delta\downarrow0}
 \frac{\Sigma_{\rm all}(E_t+\delta)-S(E_t+\delta)}{\delta^3}
 =\frac{D'(E_t+)^3}{6s^3}.
\]
For an even mixture the negative half is identical. For odd \(p\), it suffices to check all compact negative-overlap subintervals away from \(-1\), with the antipodal exclusion below. This is a sufficient condition for the proof. A raw positive excess, if found, would obstruct this particular remote comparison without determining the quenched answer.

**[Rigorous on certified parameter ranges.]** The rows of [certified-ranges.csv](certified-ranges.csv) give complete parameter intervals on which the scalar hypotheses hold and the cubic conclusion follows. In the same rows the interval
\[
 E_m<E\le E_m+\sqrt{2c}/8192
\]
has \(0<S_{-,\max}(E)\le S_{+,\max}(E)<\Sigma_{\max}(E)\). The right endpoint is an explicit guaranteed depth. The full maximal positivity interval may extend further. The same cutoff test at \(E_m\) also gives the matching cubic at the maxima onset by the profile argument below. Set \(a_{\max}(E)=\min(a_0(E),(pE-2\sqrt B)/h)\) and replace \(D'(E_t+)\) with \(a_{\max}'(E_m+)\). At the join \(u=p-3\) the right derivative is \(p/h\).

## The raw overlap inequality

Use energies in units \(\sqrt{2c}\). The normalized quadratic and pure component variances are \(1/2,u/p\). Put \(m=a_c=(2+u)/(1+u)\), \(j=m/2\), and \(z=E/\sqrt{2c}-j\). Write \(x=q^2,\ t=q^{p-2},\ R=(1-t)/(1-x),\ L=uR(2+u+ut)/(1+u)^2\). In the interior \(-1<q<1\), the equal-mark pair excess is
\[
 \frac{\Delta(q)}{q^2}
 =-\frac{\log(1+xL)}{2x}
 +\frac{2j^2}{1+x}+\frac{p z^2t}{u(1+xt)}
 -\frac{Z^2}{T},\qquad
 Z=\frac{2j}{1+x}+\frac{pzt}{1+xt},\quad
 T=\frac2{1+x}+\frac{put}{1+xt}+uR .                     \tag{1}
\]
Indeed the transverse gradient correlations are \(\xi'(q)/A\). The symmetric planar gradient has variance \(P=A+(1-q^2)\xi''(q)-q\xi'(q)\) in original units. The symmetric value covariance is diagonal with entries \(c_i(1+q^i)\) before gradient conditioning. Its Schur subtraction uses cross entries \(ic_i q^{i-1}\sqrt{1-q^2}\). Inverting this rank-one subtraction gives (1). The antisymmetric value cost is nonnegative for different marks and may be discarded for the remote upper. For fixed non-antipodal directions the jets have full rank: a quadratic interpolates two values on their plane, and a polynomial of degree \(p\ge4\) interpolates the two values and planar derivatives of the pure term in an affine sphere chart, after homogenization. The transverse gradient blocks are positive definite since \(|\xi'(q)|<A\) in the interior.

At \(+1\), \(R\to(p-2)/2\) and \(T>0\). The extending symmetric cost controls independently perturbed marks on approach to this endpoint. The unreduced planar Gaussian determinant is a polynomial in \(q\), as derivative-value factors containing one \(\sqrt{1-q^2}\) occur in pairs in its determinant expansion. It has finite vanishing order at each endpoint. With \(1-q^2\ge N^{-7}\) its inverse square root contributes a polynomial factor, as do the residual angular prefactors. The transverse clipped determinant upper and the one-point upper determinant gate used in the spherical v2 proof apply for every fixed \(p\). On the global \(C^3\) cutoff two distinct accepted smooth roots have distance at least a constant times \(N^{-3}\) by the smallest-singular-value test and the Hessian Lipschitz bound. Evenness gives the negative-end reduction for even \(p\). For odd \(p\), \(F_p(v)=(F(v)-F(-v))/2\) has a bounded Lipschitz constant under the same cutoff. At both onsets \(z>0\): for \(u<p-3\) the all-critical mark is \(z=m u[1+2(p-1)u/p]/(2+pu)\), and on the exterior branch it is \(u(1+u/p)/(1+u)\). The maximum onset is at least the all-critical one. Two accepted marks near \(+z\) therefore require \(\operatorname{dist}(v,-v')\ge 2(z-\epsilon)\sqrt{2c}/K_0\). This disposes of the odd antipodal endpoint. On the remaining compact interval the symmetric covariance has a bounded inverse.

## Central pairs for degrees four and five as well as higher degrees

**[Proof.]** Conditional on a typical quadratic matrix \(M\), keep the inverse-jet-density, inverse-determinant weighted count and the positive-direction shell of [the baseline weighted lemma](../../K/spherical-complexity-v2/sections/weighted.tex). Work with the physical normalization for energies in this paragraph. The directional density \(f\) is bounded below at the fixed target, with \(f(x)\le C/(2-x)\) relative to the semicircle \(\rho\). Put \(w_k=v^\top M^k v'\) for \(k=0,1,2\), \(q=w_0\) and \(Z_*=\max_k|w_k|\). Over the shell \(\|M\|\le3\). The shell volume, one-point Kac–Rice identity with global \(C^3\) cutoff, semicircular shifted Hessian estimate and per-root weight bound in the baseline proof use only that \(p\) is fixed, its pure value and derivative variances are positive and the independent pure Hessian has variance \(p(p-1)b/N\). The polynomial \(C^3\) net has \(p\) factors. In the marked two-point formula the reciprocal weights cancel the determinants.

For small \(|q|\) whiten the pure value and gradient at each point. The diagonal covariance is identity and the off-diagonal block has norm \(O_p(|q|^{p-2})\). For a bounded target window the squared norm of the combined whitened target is \(O_{p,c}(N)\). The log determinant has no linear trace term and its absolute value is at most \(C N |q|^{2p-4}\). The quadratic remainder in the inverse is bounded by the same quantity using its operator norm. The linear inverse term needs a sharper estimate. The pure value-value covariance is \(q^p\). The value-gradient contractions are bounded by \(C N |q|^{p-1}Z_*\), since longitudinal residual-gradient projections are proportional to \(w_1-a_vq\) and \(w_1-a_{v'}q\). For gradient-gradient targets the projection inner product is \(w_2-(a_v+a_{v'})w_1+a_va_{v'}q\), where \(a_v=v^\top M v\); the rank-one derivative term uses the product of the two longitudinal projections. Their bounds are \(CN(|q|^{p-1} Z_*+|q|^{p-2} Z_*^2)\). Since \(2p-4\ge4\), the resulting density ratio is at most \(\exp(CN Z_*^4)\) for \(Z_*\le1\). A second bound, for arbitrary bounded \(Z_*\) and \(|q|\) small, is \(\exp(CN|q|^{p-2})\). Constants here are uniform over shells and partitions at this fixed mixture and over a compact range of targets.

Here is a tail estimate uniform over meshes and over profiles satisfying the common envelope. Fix a partition into bins of masses \(\rho_i\), and set \(d_i=\rho_i^{-1}\int_i f\,d\rho\). Since \(\rho\{f>t\}\le C_1 t^{-3/2}\), integrating the distribution bound gives \(\int_A f\,d\rho\le C_2\rho(A)^{1/3}\) for every measurable \(A\). Apply this to the union of bins with \(d_i>T\). Its \(\rho\)-mass is at most \(C_3T^{-3/2}\); its \(f\rho\)-mass is at most \(C_4T^{-1/2}\). Layer integration also gives \(\sum_{d_i\le T}\rho_i d_i^2\le C_5\sqrt T\). These constants are independent of the partition.

Conditional on shell masses at both points and the entire direction \(v\), the directions of \(v'\) are independent uniform unit vectors in each bin. The contribution of the bins \(d_i>T\) to any \(w_k\) has absolute value at most \(3^k(1+\beta)\sum_{d_i>T}\rho_i d_i\), where \(\beta\) is the relative mass tolerance. In the remaining bins the uniform-vector linear-form moment bound gives a centered sub-Gaussian with variance parameter at most \(C\sum_{d_i\le T}\rho_i d_i^2/N\). Indeed \(n_i/N\ge\rho_i/2\) for all bins eventually at fixed mesh and both realized masses are at most \((1+\beta)d_i\rho_i\). Choose \(T=(2C_6/z)^2\) so that the discarded terms are at most \(z/2\); a union bound yields
\[
 \Pr(Z_*>z)\le 6\exp(-c N z^3).
\]
At each fixed finite mesh the same calculation omitting the cutoff gives a Gaussian tail \(6\exp(-c_{\rm mesh}N z^2)\). For the innermost bound which must survive mesh refinement at a fixed trial, one can use a *bounded* approximation to that trial as described below. Then \(\sum\rho_i d_i^2\le\|f\|_\infty^2\) uniformly in mesh. Compact-target lower bounds on the density may still depend on the fixed trial.

Choose \(z_0>0\) small enough to absorb \(C z^4\) into \(c z^3/2\) on \((0,z_0]\). It is independent of the mesh and near-contact energies for a fixed envelope constant. In \(Z_*\le N^{-1/3}\) the ratio is at most \(1+o(1)\). From \(N^{-1/3}\) to a small fixed inner \(z_f\) use the fixed-trial Gaussian tail to absorb the fourth power, integrating by parts; the error is polynomial times \(\exp(-c_f N^{1/3})\). Between \(z_f\) and \(z_0\) use the cubic tail. On \(Z_*\ge z_0\) and \(|q|\le q_0\), choose \(q_0>0\) so small that the coarse log ratio \(C q_0^{p-2}<c z_0^3/2\); the cubic tail again gives exponential suppression. This choice of \(q_0\) is uniform as the profile approaches the edge at fixed taper parameter. These estimates also hold at fixed mesh for an unbounded integrable trial: the innermost Gaussian radius is chosen after fixing all boxes, and the uniform cubic estimate links it to \(z_0\).

Outside \(|q|<q_0\) the uniform individual bound on each accepted weight removes the conditional density denominators before averaging over \(M\). The raw comparison (1) on this compact overlap set, including the one-sided endpoint bounds above, has a strictly negative margin at the reference marks. The margin persists under sufficiently small displacements of energy, mean, and determinant tolerance. Diagonal contributions cost one exponentially small individual weight if the reference single-state rate is positive. Thus \(\mathbb EY=1-o(1)\), \(\mathbb EY^2\le1+o(1)\), and the per-root weight gives the stated high-probability counts. At the all-critical onset positivity follows from \(P>E_t\), the strict upper loss at \(P\), and strict decrease of the annealed profile on the positive axis; on the maxima intervals the program verifies a positive lower directly.

## Matching the directional cost

The continuous-plus-atom contact law in the baseline weighted proof depends on \(m,s\) only. At \(m=a_c,\ k=m-1=1-s\in(0,1)\). For \(m>a_c\) put \(d=2-m,\ t_0=s/d-1,\ k=m-1-t_0,\ \alpha=t_0/(1-k)\). The positive measure
\[
 \rho(dx)\,\frac{d}{(2-x)(1+k^2-kx)}+\alpha\delta_2
\]
has moments \(1,m,m^2+s\); these follow by expanding \(w(1-(1-t_0)w)/[(1-w)^2(1-kw)]\) in \(1/X\), \(X=w+1/w\). Replace the atom by semicircle mass on \([2-\kappa t_0^2,2]\) normalized to \(\alpha\). Each moment through order two changes by \(O_{p,c}(\kappa t_0^3)\), and the mean decreases strictly. The reverse log-entropy of the continuous part before smearing is \(m^2/4+(s-1-\log s)/2 +t_0^3/6+O(t_0^4)\); smearing can only reduce its cost. At fixed \(\kappa\) the profiles have a common \(C_\kappa/(2-x)\) bound. If bounded trials are preferred, cap the density at a large height and normalize: the changes in the mass, both moments and \(\int\log f\,d\rho\) tend to zero at each fixed trial by dominated convergence. Choose the error smaller than both the positive Hessian slack if required and \(t_0^4\). At a fixed contact mark one can pass to the exact trial after taking the volume limit. Single-state weighted rate at a profile with mean \(m'\) and variance \(v'\) is
\[
 (1-\log(pb))/2+\Omega_B(pE-hm')-(E-gm')^2/(2b)-c v'/(pb)
 +\tfrac12\int\log f\,d\rho .
\]
These terms are locally Lipschitz in the moments. Substituting the smeared profile therefore yields the optimal annealed rate less \(t_0^3/6+C\kappa t_0^3+O(t_0^4)\). For all indices take \(m=a_0(E)\), for maxima take \(m=a_{\max}(E)\); for a constrained optimum on the Hessian edge the decrease of the mean makes the shift strictly above \(2\sqrt B\). Fix \(\kappa\), then take \(\delta\downarrow0\), then \(\kappa\downarrow0\). Combine with the spectral upper expansion in [the phase proof](../../K/spherical-complexity-v2/sections/phase.tex). This proves the stated conditional implication, including the outer branch. The same fixed law at \(m=a_c\) gives lower \(F_E(a_c)\) whenever \(r>2\sqrt B\) and the raw sign and positive rate hold at that energy.

## How to read the finite certificates

For each of the 97 integer degrees \(4,\ldots,100\), the parameter \(u\) runs continuously from \(1/2\) to the exact dyadic upper endpoint in the table. The two contact marks and, for maxima, the full normalized energy interval of length \(1/8192\) are checked. Each parameter tile lies entirely on one side of \(u=p-3\). The exterior test verifies \(T_p(u_{\rm right})>0\), and \(T_p\) decreases on this branch. For the maximum-rate lower the proof uses \(r/\sqrt B\ge2\) and the monotonicity of the semicircular potential there. For inner tiles \(z_m=(2\sqrt{1+(p-1)u}-m)/p\), for outer tiles \(z_m=u(1+u/p)/(1+u)\). The increase in normalized energy at fixed \(m\) is precisely the increase in \(z\). Thus outward evaluation of a rectangle in \(u,z-z_m\) bounds energies between its two sides without assuming convexity of the excess in energy. Check \(c=p/(p+2u)\) when translating a row back to the physical mixture.

For stable evaluation near \(q=0\) set \(\lambda=1/(1+u)\), \(\eta=z-u\lambda\), \(J(w)=(w-\log(1+w))/(2w^2)\) with \(J(0)=1/4\). Completing the square at the trial \(\lambda\) in (1) gives exactly
\[
\begin{split}
\frac{\Delta}{q^4}={}&L^2J(xL)
-\frac{(u\lambda)^2}{2}\left[\frac1{1+x}+\sum_{j=0}^{p-4}x^j\right]
+\frac p u\,\frac{\eta^2 q^{p-4}}{1+q^p}\\
&-\frac{x}{T}\left[\frac{p\eta q^{p-4}}{1+q^p}
-u\lambda\left(\frac1{1+x}+\frac{1-q^{p-4}}{1-q^2}\right)\right]^2 .
\end{split}
\]
Here \(J(w)=\frac12\int_0^1 t/(1+wt)\,dt\) decreases for \(w\ge0\). The checker uses both this identity and (1). Very close to the odd negative endpoint it can drop the nonpositive entropy and regression terms, and bound the remaining expression after multiplication by \((1+x)(1+q^p)\); the endpoint itself is excluded geometrically as above. All basic binary64 operations use outward neighbors with contraction and fast-math disabled. IEEE square root is widened; the logarithm uses exact power-of-two reduction, the atanh series and its geometric remainder. The stored endpoints for \(\log 2\) follow by bounding \(2\sum_{i=0}^{23}(1/3)^{2i+1}/(2i+1)\) and its geometric remainder by rationals. The compile-time platform must support binary64 with subnormals, round-to-nearest and ordinary IEEE operations as in the supplied command. Split endpoints are common to both children; the recursion returns a successful interval only if the entire closed overlap interval passes. Each degree's output is additionally tested by deleting a parameter cell. At \(p=6,\ u=9/7,\ q=1/2\), a two-sided point evaluation rejects a stronger threshold on the same contact excess.

Finally no single, strictly positive *subground* neighborhood width in physical energy can work uniformly on the entire open region even if all pointwise coefficients match. At fixed \(p\), coupling the two pure Hamiltonians gives continuity of \(P(c)\) on a compact interior interval: the difference of their maxima per spin is bounded by the changes of amplitudes times their individual suprema per spin, bounded in probability by a Gaussian tensor net. \(E_t(c)\) is continuous from the branch formulas and meets \(P(c)\) at \(c_*(p)\). Thus \(P(c)-E_t(c)\downarrow0\) in the sense of convergence to zero as \(c\downarrow c_*(p)\). The main obstruction for *fixed* \(p,c\) in the companion small-\(u\) calculation is a different effect.

## Through the ground-depth parameter boundary

For every \(p=4,\ldots,100\) the independent checker also covers the remaining exterior contact interval between the right endpoint in the fixed-width table and \(W_p\). In [boundary-ranges.csv](boundary-ranges.csv) the actual dyadic test endpoint is slightly *above* \(W_p\), proved by the directed strict sign of \(T_p\) and its monotonicity on this branch. Only \(u<W_p\) is used for the count conclusion. In contact mode the checker tests the joint mark at the onset, where the two onsets coincide. For each fixed \(u\) in this interval the certified sign near zero is strictly negative after division by \(q^4\). Away from zero the compact sign persists under sufficiently small perturbations of energy at fixed \(a_c\). At the odd antipode use the deterministic energy exclusion, uniformly for close marks. The annealed single-state rate is strictly positive at the onset for \(u<W_p\) by the ground comparison. Also \(r\ge2\sqrt B\) there. Both strict inequalities needed for the lower therefore hold just above \(E_m\), with a width depending on the mixture. This yields the cubic equality for all critical points and an open interval of strictly positive separated maxima throughout
\[
  4\le p\le100,\quad \tfrac12\le u<W_p
  \quad\Longleftrightarrow\quad c_*(p)<c\le p/(p+1).
\]
This last step supplies no uniform width near \(W_p\).

## A computable positive-width formula at a certified maxima contact

The following recipe can be used when the all-overlap maxima contact certificate has a strictly negative normalized upper on compact overlaps, including the limit at zero. In particular it applies to the parameter bands and small-admixture cases reported above. Use the normalized marks \(j=m/2,z_m=E_m/\sqrt{2c}-j>0\), and \(J_m=F_{E_m}(a_c)>0\) in the notation of the main text. For even \(p\) let \(K=[0,1]\). For odd \(p\), put \(y_0=2j^2/(2j^2+pz_m^2/u)\) and \(K=[-y_0^{1/p},1]\). On the omitted negative end, with \(y=-q^p\), dropping the entropy and regression terms in (1) gives the upper \(j^2-(p/u)z_m^2y/(1-y)\le-j^2\) for all \(z\ge z_m\). Let \(M(q,z)=\Delta(q,z)/q^4\) with its removable value at zero, using the completed-square formula. On \(K\) the denominators stay positive and \(M,\partial_z M\) extend continuously. Define
\[
 \gamma=-\max_{q\in K} M(q,z_m),\qquad
 B_1=\max_{\substack{q\in K\\ z_m\le z\le z_m+1}}|\partial_z M(q,z)|,
\]
\[
 w=\min\left\{1,\ \sqrt{z_m^2+uJ_m/p}-z_m,\
           \frac{\gamma}{2(1+B_1)}\right\}.
\]
These are optimizations of explicit scalar functions on compact intervals, amenable to subdivision. Any positive lower on \(\gamma,J_m\) and finite upper on \(B_1\) give a conservative width. With \(\gamma>0\), the mean-value theorem gives \(M(q,z)\le-\gamma/2\) up to \(z=z_m+w\). Increasing the normalized energy at fixed quadratic mark increases the semicircle logarithmic potential on the allowed upper branch. The Gaussian cost increases by at most \(p(2z_m w+w^2)/(2u)\le J_m/2\). The resulting subfamily has maxima exponent at least \(J_m/2\) on
\[
 E_m<E\le E_m+\sqrt{2c}\,w.
\]
The Hessian shift is strictly above its edge for \(E>E_m\). Positivity itself puts these energies at or below \(P\) by ground-state convergence. The strict spectral upper then supplies the other inequality. This width guarantees positivity and strict loss; it does not identify the last energy with positive quenched complexity.

For every integer degree 4 through 11 the [exact bivariate certificates](../pairs-general/finite-ranges.csv) supply the remaining interval from zero to one half in the mixing parameter. The odd-degree checks include negative overlaps. Combined with the exterior tests this proves both the all-critical cubic and a positive interval of separated maxima throughout the open subground phase at these eight degrees. [Exact tiling and omission controls](../pairs-general/finite-tiling.txt)
