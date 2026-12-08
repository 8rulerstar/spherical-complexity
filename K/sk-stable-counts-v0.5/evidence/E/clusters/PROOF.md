# Hamming neighbors of a stable SK configuration

[증명] Write $J_{ij}=J_{ji}=g_{ij}/\sqrt n$ for $i<j$, with independent standard normals and $J_{ii}=0$. For a spin $x$ write $h_i=x_i(Jx)_i$, $e_x=\sum_i h_i/(2n)$, $v_x=n^{-1}\sum_i(h_i-2e_x)^2$. A tagged state belongs to the cap family if $h_i\ge0$, $|e_x-e|<\eta$ and $v_x\le2-2e_x$. In all rates the order of limits is $n\to\infty$ then $\eta\downarrow0$. A neighbor is any other zero-margin stable spin at Hamming distance $1$ through $\lfloor\delta n\rfloor$, of any energy and variance. Equivalently use the quotient by global sign and distance $\min(d_H(x,y),d_H(x,-y))$. For $\delta<1/2$ a neighboring class has one orientation in the ball. Using signed configurations or classes changes these exponents by zero.

| $e$ | Cap exponent $J$ in expectation | Radius $\delta_0$ preserving the isolated annealed rate | Fixed-$\delta_0$ low-degree and packing typical rate | Literal isolation typical lower rate at $\delta=.00004629$ | At $\delta=.000000378$ |
|---:|---:|---:|---:|---:|---:|
| .72 | .06737887863386 | .000040 | $J$ | .05189837295 | .06575186771 |
| .74 | .03243940181865 | .000022 | $J$ | .02076588206 | .03108095007 |
| .75 | .01258870743325 | .000014 | at least .00284909684 | .00284909684 | .00284909684 |

[증명] [구간산술 인증] The typical lower bounds are rounded down. “Low-degree” means at most $\exp(\kappa n)$ stable neighbors for **any fixed** $\kappa>0$. Packing means the largest subset of tagged states with pairwise distances exceeding $\delta_0 n$. Typical means probability tending to one for every strictly smaller exponent. The table distinguishes the two operations from having exactly zero neighbors. At $e=.75,q=.83$, excluding even every neighbor within a fixed radius $5\cdot10^{-11} n$ still leaves pair excess above $0.00050620$. The sign at $q=.83$ for literal isolation at the larger radius $.000014$ is undetermined here. [Radius certificates](pruning.log) · [Pair cover](finite.log) · [Isolated-pair witness](persistent.log)

## 1. Literal isolation from a positive field margin

[증명] For $S=\{i:x_i\ne y_i\}$, $k=|S|$, put $u_i=x_i\mathbf1_{i\in S}$. On $S$ one has $h_i(x)+h_i(y)=2x_i(Ju)_i$. If $x$ is $b$-stable and $y$ is stable, then $bk\le2u^TJu$. At $k=1$ this is impossible for $b>0$. For each signed support of size $k\ge2$, $u^TJu$ has variance $2k(k-1)/n$. Its probability of exceeding $bk/2$ is at most $\exp[-nb^2k/(16(k-1))]$. Union over the $2^k\binom nk$ signed supports gives, for $\delta<1/2$,
$$
 \mathbb P\{\text{some } b\text{-stable spin has a stable neighbor}\}
 \le n\exp\{-n[b^2/16-H_2(\delta)-\delta\log2]\}.
$$
This counts supports only once for all possible anchors. The positive lower rates at $.72,.74$ use a trial at $b=.01$ or $.093$ with variance $2-2e-.001$. At $.75$ the existing trial uses $.093$ and $.4999$. The finite-dimensional gate amplification gives final margin $.00999$ or $.09299$, respectively. The strict radius inequalities hold at $.000000378$ and $.00004629$. Their values follow by inserting the **final** margin. See also the sparse SK estimates of Huang and Sellke, Lemma 2.5, and Sellke, Proposition 2.3. [Independent scalar and radius calculations](independent.log) · [Previous positive-margin bound](../pair-law/positive/PROOF.md) · [Sources](sources.md)

[증명] [구간산술 인증] For the four additional margin and variance choices the pair verifier uses the shifted positive orthant integral and Gaussian tangent majorant of the positive-margin proof. For $0\le q\le.005$ it controls the second derivative using the shared canonical tilt and shifts $e\pm evq/(2-v)$. At zero the constant and linear terms vanish by the exact matching and exchange symmetry. On $.005\le q\le.998$ it verifies negative value with an interval derivative and fixed trial parameters per leaf. At higher overlap use $H_2(.001)<s$. The leaf endpoints are checked as exact fractions. At $q=.5$, changing the agreement shift by $.5$ makes the same signed test positive in all four rows. The resulting upper bounds for $R(.5)-2s$ are respectively $-.00462325,-.00535776,-.00150854,-.00219943$ in the order of the log. Evenness of the pair quantity and the Hamming endpoint bound cover $|q|\to1$. Positive-probability counts follow from the local Gaussian $O(n^{-1/2})$ prefactor at each overlap and strictly negative central curvature, as detailed in the linked proof. Taking the order statistic of the minimum over the coordinate, norm and energy slacks gives concentration and the indicated **relaxed** target margin. Intersecting two events whose probabilities tend to one gives the literal isolated-state count. [Verifier](finite.py) · [Proof of tilts, prefactors and amplification](../lower/continuation.md) · [Complete partition](boxes.csv)

## 2. A tagged-pair bound with unrestricted neighbor

[증명] At the chosen $e$ set $m=2e,V=2-2e,M=m^2+V$. Let $\lambda,g$ be the canonical scalar tilts of the truncated Gaussian with moments $m,M$, where $g<0$. Define $w(h)=\mathbf1_{h\ge0}\exp(\lambda h+gh^2)$, $K=\exp(-\lambda^2/(4g))$, $I(z)=\mathbb E_{N(z,1)}w(h)$ and $f(z)=-z^2/2+\log I(z)$. Gaussian convolution preserves log concavity, hence $f(z)\le f(e)-(z-e)^2/2$ because $f'(e)=m-2e=0$. The pressure is $F=\log2+f(e)$ and $J=F-\lambda m-gM$. Write $W_x=\prod_i w(h_i(x))$.

[증명] For a fixed pair at distance $k=dn$, drop all factors of the partner and tagged constraints on the $k$ differing coordinates at cost $K^k$. On agreement coordinates the two fields equal $U_i+C_i,U_i-C_i$. The $C_i$ are independent $N(0,d)$ from the edges to disagreement vertices. On the agreement block sum the internal edges. Its diagonal covariance is $(n-k-1)/n$ and its off-diagonal covariance is $1/n$ after spin gauge. Thus conditional on a common $z\sim N(0,1/n)$, the $U_i$ are independent $N(z,1-d-2/n)$, independent also of the $C_i$. This calculation discards the minority requirements before decoupling, so the two cross-block sum constraints do not condition the retained rows. Let $I_d(z)$ be the expected retained row weight, with both inequalities; let $I_\alpha(z)$ be the single-field integral with $\alpha=1-2/n$. Pointwise Gaussian domination gives $I_\alpha(z)\le I(z)/\sqrt\alpha$.

[증명] A wedge omitted by $I_d$ is $0<C<3\sqrt d$, $-C<U<C$. On it $h=U+C\in[0,6\sqrt d]$ and $e^{\lambda h+gh^2}\ge1$ for all certified radii. When $|z-e|\le.1$, $n\ge100$, the internal Gaussian density in that wedge is at least $\phi((.85+3\sqrt{\delta_0})/\sqrt{.97})$. Thus $I_\alpha-I_d\ge 2[\phi(0)-\phi(3)]\phi((.85+3\sqrt{\delta_0})/\sqrt{.97})\sqrt d$. Dividing by a certified uniform upper bound on $I_\alpha$ gives $I_d\le I_\alpha\exp(-c\sqrt d)$. The upper bounds on $I_\alpha$ used were $2.44,3.27,3.85$. The code directly bounds the closed Gaussian integral on forty consecutive $z$ panels. At $|z-e|>.1$ one can instead spend $(z-e)^2/4\ge.0025>c\sqrt{\delta_0}$ from the shift penalty, keeping the other quarter for integration. Consequently, uniformly in $z,1\le k\le\delta_0 n$,
$$
 -z^2/2+(1-d)\log I_d(z)+d\log K
 \le f(e)+d[\log K-f(e)]-(1-d)[(z-e)^2/4+c\sqrt d]+O(n^{-1}).
$$
Here the decomposition $-z^2/2+(1-d)\log I(z)+d\log K=(1-d)f(z)+d\log K-dz^2/2$ only drops a negative term. In the central $z$ range one may keep half the unused shift penalty. The uniform $O(n^{-1})$ comes from $-\tfrac12\log\alpha$.

[증명] The code bounds $\log K-f(e)<1.2$, and $H_2(d)\le d(1-\log d)$. On these radii $\sqrt d(2.2-\log d)$ increases with $d$. Including the $\binom nk$ choices and integrating the remaining Gaussian gives a constant $C$ independent of $n,k$ and
$$
 \mathbb E\sum_x W_x\,\#\{y\text{ stable}:d_H(x,y)=k\}
 \le C e^{nF-\gamma\sqrt{nk}},
 \qquad \gamma=(1-\delta_0)c-\sqrt{\delta_0}(2.2-\log\delta_0)>0 .
$$
The three lower bounds for $\gamma$ are $.00944707,.00488783,.00573144$. Increasing the radius to $.00015$ makes the same sufficient test fail at each energy. A direct quadrature implementation also checks the coefficients without using the interval normal formulas. [Directed proof and controls](pruning.py) · [Independent check](independent.py)

[증명] The single weighted expectation is at least a constant times $e^{nF}$: integrate its common shift on a width $n^{-1/2}$ about $e$ and use the smooth single Gaussian integral and its stationary derivative there. It has the matching upper bound by concavity. Under this weighted expectation the tagged empirical mean and second moment concentrate exponentially in any fixed open neighborhood of $m,M$, by conditioning on $z$ and continuity of their moment-generating function. Summing the last estimate over $k$ shows that the expected **weighted** loss from deleting all anchors with a neighbor is $O(ne^{-\gamma\sqrt n})$ relative to total weighted mass. Removing the weights on a two-sided moment neighborhood costs $\exp[n(\lambda m+gM+O(\eta))]$. For the hard cap choose variance slightly below $V$ before taking $n\to\infty$, then send the slack down. Strict signs and finite-panel upper bounds in the certificate persist under this small parameter change. This enforces $v_x\le2-2e_x$ throughout the internal gate and gives the same $J$ in the limit. For the reverse bound, on the cap gate $W_x\ge\exp[n(\lambda m+gM-O(\eta))]$. This proves the exact isolated annealed rate in the table.

[증명] For any fixed $r\in(0,\delta_0)$, the expected **unweighted** number of tagged anchors with a stable neighbor in $[rn,\delta_0 n]$ is at most $\exp[n(J-\gamma\sqrt r+O(\eta)+o(1))]$, by the one-sided cap estimate. Markov gives the same bound in probability after losing half that gap. At $.72,.74$ the existing cap count has typical exponent $J$. For small enough windows, subtracting these bad anchors preserves its lower exponent. All remaining anchors have at most $\exp[nH_2(r)+o(n)]$ neighbors, including either orientation if needed. Choose $r$ so $H_2(r)<\kappa$. Greedy packing of the remaining anchors loses at most a factor $1+\exp(\kappa n)$. Sending $\kappa\downarrow0$ proves the claimed packing rate. At $.75$ we only have the lower rate from Section 1. Fixed-radius literal isolation at $.72,.74$ has the annealed equality and the explicit typical lower bounds, while a typical equality for literal isolation at the tabulated $\delta_0$ would require finer fluctuation control. The stretched-exponential loss at $k=1$ cannot simply be subtracted from a lower bound of the form $e^{n(J-o(1))}$. [Cap typical-count input](../lower/exact/METHODS.md)

## 3. A correlated pair survives isolation at depth 0.75

[증명] Take overlap $q=.83$, weights $w_\pm=(1\pm q)/2$, the two continuous block laws $P_s$ with means and exchange symmetry in the previous 128-bin certificate, and their shifts $z_s$. Write $Q_s$ for the quadratic term in minus the logarithm of the $N((z_s,z_s),\left(\begin{smallmatrix}1&sq\\sq&1\end{smallmatrix}\right))$ density. Let $G=\sum_s w_s E_{P_s} Q_s$. Apply the **same** map $h\mapsto b+c h$ to both field coordinates, $c=1-b/m$, $m=1.5$. Each global mean stays $m$, its variance becomes $c^2/2<1/2$, every field exceeds $b$, and exchange symmetry preserves the cross-field bridge. Each row's differential entropy changes by $2\log c$. With shifts $z'_s=b+cz_s$ the quadratic expectation becomes $c^2G$. Therefore the attained pair exponent above **the original** $2J$ is exactly
$$
 (B_0-2J)+2\log c+(1-c^2)G-\tfrac12\sum_s[(b+cz_s)^2-z_s^2].
$$
At $b=.001$ this exceeds $.00050620654$. At $.002$ the same trial is strictly negative. The directed calculation uses exact masses and outward normal quantile bounds, and the second implementation directly integrates the affine image density and entropy of every bin. The lower use of these continuous trials in the finite Gaussian model, including the shared cross-block sum, follows by the same conditioned local-limit calculation as for the original trial. The affine map preserves its tail and regularity assumptions. The count here has mean and variance constraints; the transformed marginal differs from the prescribed zero-margin law. [Original finite-model witness](../pair-law/PROOF.md) · [Directed evaluation](persistent.py) · [Independent quadrature](persistent_independent.py)

[증명] Condition on the entire pair of field vectors, or equivalently on $T=(Jx,Jy)$, for fixed spins $x,y$. On events used in the lower bound both empirical raw second moments are below $3$, hence $\|T\|_2\le\sqrt{6n}$. For $|q|\le.831$ and sufficiently large $n$, every positive eigenvalue of $\operatorname{Cov}(T)$ is at least $.16$. Indeed, for full GOE of diagonal variance $2/n$, take an orthonormal basis of the span of $x,y$. After expressing the columns $x/\sqrt n,y/\sqrt n$ in this basis, the map on the two output columns has least singular value $\sqrt{1-|q|}$. Before this map the covariance consists of independent off-span entries of variance one and a symmetric $2$ by $2$ Gaussian block of nonzero covariance eigenvalues two; its sole null direction is skew symmetry. The output linear map yields least positive covariance eigenvalue at least $1-|q|$, by the singular-value variational principle applied on the orthogonal complement of the input kernel of the rectangular Gaussian map. Dropping diagonal entries subtracts a block-diagonal positive matrix of operator norm at most $4/n$. The relation $x^TJy=y^TJx$ remains exact. Eigenvalue interlacing under an operator norm perturbation now gives the bound including rounding $q$ to feasible overlaps.

[증명] For a sparse signed vector $u$ on $k$ positions, the covariance of $A=u^TJu$ with $(Jx)_i$ equals $2u_i\sum_{j\ne i}u_j x_j/n$, and similarly for $y$. Thus $\|\operatorname{Cov}(A,T)\|_2\le2\sqrt2 k\sqrt k/n$. Gaussian regression on the support of $T$ gives
$$
 |\mathbb E[A\mid T]|\le (4\sqrt3/.16)k\sqrt{k/n},\qquad
 \operatorname{Var}(A\mid T)\le2k(k-1)/n.
$$
If either tagged state has a stable neighbor at distance $k$, Section 1 gives $A\ge bk/2$ with $u$ the restriction of that particular state to the difference set. There are only $2\binom nk$ support and anchor choices now. For $\delta=5\cdot10^{-11}$ and $a=b/2-(4\sqrt3/.16)\sqrt\delta>0$, the conditional probability of any such neighbor is bounded by $2n\exp[-n(a^2/4-H_2(\delta))]$. The exponent slack exceeds $8.1549\cdot10^{-9}$ uniformly over the conditioned fields. Multiplication of the lower pair count by this conditional survival probability preserves its exponential rate. Thus at this positive radius, the isolated cap count itself has a normalized second moment with strictly positive exponential excess. This also holds at any smaller fixed radius, for every degree-truncated subfamily containing isolated anchors and contained in the cap, and for every maximal separated subset in the cap graph: every isolated cap point is compulsory and every one-state expectation is bounded by the cap expectation. The antipodal quotient only changes constant factors. For an arbitrary selection that may discard isolated points this inheritance requires a separate inclusion argument. The witness does not bound the typical SK complexity from above.

## 4. Effect of choosing representatives

[증명] If $N_x$ counts neighbors in the graph of stable classes, exact isolation tests $1_{N_x=0}$. Its finite inclusion-exclusion formula is $\sum_j(-1)^j\binom{N_x}{j}$. The term $j=1$ is a tagged pair observable. For $j\ge2$ it involves at least three configurations. Similarly give each vertex an independent continuous random priority and retain a vertex precisely when it has the lowest priority among its neighbors and itself. Its inclusion chance is $1/(1+N_x)$, giving the Caro-Wei size bound by expectation over priorities. For two nonadjacent vertices of degrees $d_x,d_y$ sharing $a$ neighbors, their joint inclusion chance is
$$
 \int_0^1\int_0^1(1-u)^{d_x-a}(1-v)^{d_y-a}(1-\max(u,v))^a\,du\,dv .
$$
The common-neighbor count is another three-state observable. This construction always includes isolated vertices, so the witness applies even after averaging priorities. Between retained representatives at $1\le d_H\le\delta n$ the pair count is exactly zero, with pair rate $-\infty$. The witness has Hamming distance $.085 n$. To eliminate it solely by forbidding that distance would require $\delta\ge.085$, far outside these controlled radii. Pruning at intermediate radii could affect its weight indirectly. A calculation for those radii needs the probabilities of neighbors under the two-field conditioned disorder, or an encoding of clusters with computable weights, as in regular NAE-SAT. Connected components of a graph that only joins stable points one spin apart are singletons a.s. for Gaussian SK: flipping one spin negates its own nonzero local field. That particular graph does not describe macroscopic clustering.

## Reproduction and files

[증명] From this directory the directed scalar and witness checks use Python 3 and the adjacent field and pair-law inputs. The full overlap checker also requires python-flint 0.8.0. The three numerical programs require SciPy and NumPy. Each program writes any generated files beside itself. The displayed numbers in the leaf table are for convenient inspection; the decision in each leaf uses the Arb upper endpoint. [Literature and search limits](sources.md)

```sh
python3 -B pruning.py
python3 -B persistent.py
python3 -B trials.py
python3 -B finite.py
python3 -B independent.py
python3 -B persistent_independent.py
```

* `PROOF.md`, `LOG.md`, `sources.md` contain the arguments, chronological record and literature checks.
* `one.py` provides scalar moment and radius enclosures.
* `pruning.py`, `pruning.csv`, `pruning.log` are the tagged-neighbor inequality, table and real controls.
* `trials.py`, `dual.csv` are numerical overlap-dual proposals.
* `finite.py`, `boxes.csv`, `finite.log` give the four continuous overlap covers and mutation controls.
* `independent.py`, `independent.log` give direct scalar quadratures, radii, and signed checks.
* `persistent.py`, `persistent.log`, `persistent_independent.py`, `persistent-independent.log` are the isolated correlated-pair witness, controlled failed variants, and independent integration.
