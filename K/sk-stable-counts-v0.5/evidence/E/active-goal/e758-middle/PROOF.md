# A feasible correlated pair at energy .758

[증명 / 구간산술 인증] Consider the .7578 sextic translated upward by .0004 in its field coordinate, with \(a=-.125739\) and \(\tau=.99\) as the Rayleigh diagonal and squared residual. The excess at \(q=.97\) over twice the single exponent is **greater than .0001249615**. Both replicas have the entire required one-site law. The conclusion also applies when imposing its eight polynomial moments, clipped moments and finite empirical histograms. Thus this particular subfamily cannot supply an exponential-scale product second moment throughout the overlap interval. Its single exponent exceeds .00135019534 and its terminal bound remains valid. [Single and terminal](../second-tail/PROOF.md) · [Independent directed value](audit.log)

## A continuous joint law with exact marginals

[증명] Write \(\mu\) for the translated law, \(m=1.516\), \(v=\operatorname{Var}\mu\), \(U=(X-m)/\sqrt v\), \(f_s=(1+sq)/2\). Partition \([.0054,5.2504]\) into 512 equal-length intervals \(I_i\); let \(p_i=\mu(I_i)\), \(u_i=E[U\mid I_i]\). Use the two slopes \(d,g\) and 512 potential values \(h_i\) in the supplied decimal file as exact rational numbers. Set
\[
 L^s_{ij}=h_i+h_j+s[d(u_i+u_j)/2+g\,u_i u_j],\qquad
 k^s_{ij}=\exp(L^s_{ij})/\sum_{ab}p_ap_b\exp(L^s_{ab}).
\]
Take \(\delta=10^{-7}\), \(t_i=[1-(1-\delta)\sum_s f_s\sum_j p_jk^s_{ij}]/\delta\).
The directed tests show \(t_i>0\) in every cell. Normalization gives \(\sum_i p_i t_i=1\) exactly. On each \(I_i\times I_j\), the desired law \(P_s\) has density
\[
 K^s_{ij}=(1-\delta)k^s_{ij}+\delta t_i t_j
\]
relative to \(\mu\otimes\mu\). Both signed laws are symmetric and individually normalized. Both coordinate marginals of \(\sum_s f_sP_s\) are exactly \(\mu\). Within each cell pair the individual coordinates are independently sampled from the true conditional field distributions. In particular, the actual signed mean and product moment and the actual relative entropy are finite sums
\[
 A=\sum_{sij}sf_s p_i p_j K^s_{ij}(u_i+u_j)/2,\quad C=\sum_{sij}sf_s p_i p_j K^s_{ij}u_i u_j,\quad H=\sum_{sij} f_s p_i p_j K^s_{ij}\log K^s_{ij}.
\]
[Trial inputs](potential-512.txt) · [Numerical construction](potential.py)

## Implementing both Gaussian gates

[증명] Use the orthogonal parity channels of the [conditional norm calculation](../second-residual/PROOF.md). Put
\[
 \alpha_s=sA/\sqrt{1+sq},\ \beta_s=\sqrt{v/(1+sq)},\
 R_s=1+sC-\alpha_s^2,\ M_s=m+\alpha_s\beta_s,\ D_s=\alpha_s\beta_s,
 \quad d_s=\alpha_s^2M_s+2D_sR_s,\quad B_s=\alpha_sM_s+\beta_s R_s .
\]
Both \(R_s\) are positive. Choose the off-diagonal between the parity channels to be zero, the negative parity diagonal \(\ell_-=-.0033\), and its outside squared length \(V_-=1\). Choose the positive diagonal and length by the equations
\[
 \sum_s(d_s+R_s\ell_s)=2a,\qquad
 \sum_s[B_s^2+R_s(D_s+\ell_s)^2+R_s V_s]=2(v+a^2+\tau).
\]
The prescribed \(V_+\) is strictly positive. Conditional on their lengths, the two independent outside Gaussian column directions have inner product tending to zero in probability. With those cross terms vanishing in the window limit, the two parity components have orthogonal images. Transforming back, each physical Rayleigh and each squared norm equals half its respective sum. The bridge costs are
\[
 I=\sum_s\big[\ell_s^2/4+(V_s-1-\log V_s)/2\big].
\]
Indeed the finite-dimensional diagonal Gaussian densities give the displayed quadratic terms. Polar integration of the remaining \(n-4\) iid \(N(0,1/n)\) coordinates in each channel, or Stirling's formula for their squared length density, gives the stated radial cost. Narrowing a fixed neighborhood after \(n\) tends to infinity incurs this rate, including the zero off-diagonal and typical column angle.

[증명] For fixed overlap the Gaussian field density on the exact shared-symmetry hyperplane gives the pair excess
\[
 B_0-H+a^2/2+\tau-1-\log\tau-I,
\quad
 B_0=-\sum_s f_s\log f_s-\log 2-\tfrac12\log Q+
 \frac{-v q^2 +m\sqrt v\,qA+v q C}{Q}
 +\frac{v(1+q^2)A^2}{2Q^2},\qquad Q=1-q^2 .
\]
For clarity the lower follows by sampling the two blocks independently from these bounded positive joint densities. Their signed skew difference has mean zero by symmetry. With empirical tolerance fixed and \(q_n\to .97\) on the spin-overlap lattice, the empirical row laws and the per-site log likelihood ratios converge in probability. Changing measure back to independent reference Gaussian rows gives the entropy lower for a neighborhood of the prescribed laws, together with an arbitrarily small skew. In the orthonormal two-column Gaussian reference description, subtracting the skew component gives exactly the symmetric-slice reference distribution. On each row that subtraction is bounded by a fixed multiple of the empirical skew, uniformly near .97. To enforce hard support, condition each \(P_s\) on its two fields lying a small distance inside their support before this argument. The symmetric truncation preserves zero expected skew. Its empirical targets and row entropy converge to the stated ones as the support slack decreases, by dominated convergence on this fixed finite partition. The GOE symmetric-block Gaussian density multiplier on the projected empirical event contributes the continuous quadratic term in \(B_0\). This argument works for arbitrarily small fixed tolerances, then their decreasing limit. Histogram endpoints have zero mass. Actual row laws near the symmetric target can perturb the parity geometry by a quantity tending to zero, since \(Q,R_+,R_-\) are separated from zero; the same strict positive radial windows still give the claimed rate in the limit. [Gaussian symmetric slice](../deep-center/GAUSSIAN.md)

[증명] In passing from full GOE to a model with diagonal zero, deleting the diagonal changes each field coordinate by its own diagonal entry. In the construction above the two spin directions and the two residual directions have coordinates \(O(n^{-1/2})\) thanks to compact fields and strictly positive residual Gram eigenvalues. The component fixed by the two field columns consequently contributes \(O(1/n)\) to each diagonal. The two additional column directions in the conditional norm construction are uniform orthogonal directions up to their controlled intersection angle, with lengths in bounded intervals. Their largest coordinate tends to zero in probability, as follows by a normal tail bound and spherical normalization. The complementary GOE has uniformly \(O(1/n)\) diagonal variances. Thus the maximum matrix diagonal tends to zero in probability in the lower-bound construction. Deleting it also perturbs both Rayleigh and norm statistics by \(o(1)\), since the operator norm is bounded with probability tending to one under the same conditioning (the remaining unrestricted Gaussian matrix has bounded norm with probability tending to one by a fixed sphere-net estimate). The same contraction of support and window limits transfers the witness.

## Directed evaluations and control

[구간산술 인증] The Gauss implementation integrates each cell's mass and field mean with a Cauchy derivative bound, encloses the exact one-site mean root, and uses entropy convexity to upper-bound the cost of the completed law. It imposes both Gaussian constraints using a nearly stationary explicit trial for the diagonals and a common rescaling of the squared lengths. It gives a conservative .0001244 with radius \(5.20\cdot10^{-8}\). [Program](certificate.py) · [Output](certificate.log)

[구간산술 인증] The second implementation expands the one-site density in a Taylor series on each cell. Its Cauchy tail uses a disk of radius eight in the cell coordinate and 27 retained powers. It independently brackets the mean root, calculates \(v\) from its own integrals, and directly sums the entropy of \(K^s_{ij}\), including its correction term. It uses the explicit negative parity channel specified above. The resulting excess is \(.000124962\pm 4.54\cdot10^{-10}\). Applying the same score tester with requested threshold .000115 passes, whereas threshold .00015 fails. These thresholds test the explicit feasible score; other feasible couplings may give a higher excess. [Program](audit.py) · [Output](audit.log)

[수치만] The smoothed full marginal stationary comparison gives .0002617153156 at .97 on two Gauss meshes. The finite-cell construction sacrifices part of this score, in return for an exact marginal and an explicit expression. The eight-polynomial-moment stationary calculation alone gives about .00027299 at the same overlap. [Full-law scan](full.log) · [Eight-moment scan](scout.log)

Run from this folder with NumPy, SciPy and python-flint. Only the last two commands and the stored decimal trial are needed for the directed checks.

    python -B scout.py
    python -B full.py
    python -B potential.py 512
    python -B certificate.py
    python -B audit.py

[구간산술 인증] The completed 512-cell coupling can be transported to nearby energies without changing any standardized row moments or its row entropy. Keeping \(\ell_-=-.0033,V_-=1\) and solving the two positive-channel equalities gives a differentiable feasible score as \(m=2e\) varies. For \(a=-.125739,\tau=.99\) its derivative in \(m\) is positive throughout \(1.5156\le m\le1.516\). This **specific** witness crosses from negative to positive between .75789724120 and .75789724732. It obstructs the translated two-gate product estimate above this smaller upper end. A different coupling could produce excess already at an earlier energy. For \(a=-.12,\tau=.99\) the same witness at .758 has negative score, and the one-state rate exceeds .00170276. An upper over other couplings is necessary before this could yield a typical-count lower. [Parameter test](parameter_map.py) · [Results](parameter-map.log)
