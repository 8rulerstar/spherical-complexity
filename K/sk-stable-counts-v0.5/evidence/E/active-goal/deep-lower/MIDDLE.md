# Uniform finite-overlap comparison for the translated .755 law

[구간산술 인증] Uniformly for \(e\in[.7528,.755]\), both signs of the overlap, and every \(.04\le |q|\le .98\), the two-replica exponent with the polynomial-moment and Rayleigh gates exceeds twice its one-state exponent by less than \(-10^{-9}\). Here the .755 field law is translated by \(2(e-.755)\), so \(v,\ a\), the centered shape, and \(m-b\) are fixed. The one-state exponent equals \(J(.755)+.755^2-e^2\) by the entropy formula under translation and the same Rayleigh cost. This section treats the middle overlaps. [Fixed-energy comparison](PROOF.md) · [Translated replay](translation-7528.log)

[증명] Normalize \(U=(X-m)/\sqrt v,\ T=(X-m)/.7\), and put \(M_j=E_\mu T^j\). For six arbitrary real multipliers \(t_1,\dots,t_4,X_0,Y_0\) use the two integrals
\[
 P_s=\log\iint d\mu(x)\,d\mu(y)\,
 \exp\left[\sum_{j=1}^4t_j(T_x^j+T_y^j-2M_j)
 +sX_0(U_x+U_y)/2+sY_0U_xU_y\right].
\]
The entropy inequality on each block gives \(H\ge X_0A+Y_0C-\sum f_sP_s\), valid for all four-moment row laws, including boundaries and asymmetric laws satisfying the column constraint. For each proposed plane all its multipliers are taken as the exact stored decimal values. The floating optimization affects only the choice of trials. A zero plane is also always valid. Translation preserves all \(P_s\). [Plane proposal](planes.py)

[구간산술 인증] The verifier integrates the exponentiated symmetric quartic in \(T_x,T_y\). On each rectangle it uses tensor Gauss quadrature with positive weights. The error is bounded by iterating the univariate Gauss remainder, with its derivative bounded by Cauchy's formula on discs of radius equal to the cell width. For the complexified \(x\) direction and real \(y\) direction, bound the real exponent by its value at the two midpoints plus absolute polynomial Taylor terms, including the mixed bilinear term. Symmetry supplies the other directional remainder. All quadrature nodes, weights, one-body normalizers, moments and upper log endpoints are evaluated with directed Arb arithmetic. The .04 to .98 run used 52 banks and 1,876 single-sign log normalizers. An independent direct numerical integration, with its own adaptive calibration of the one-site law, disagreed with no enclosure by more than \(1.7\cdot10^{-8}\). [Directed integrals](plane_integrals.py) · [Numerical comparison](check_integrals.py) · [Output](independent-integrals.log)

[증명] Start the covering from \((A,C)\in[-1,1]^2\) at all \(q\) in a prescribed slab. Discard a box only if \(K=A^2/Q>1,\ |C+qK|>1-K\), or a forced block mean is below \(b\). Otherwise test a plane against \(F=B_0+\Gamma\). Its upper is \(F-X_0A-Y_0C+(P_++P_-+q(P_+-P_-))/2\). The verifier uses both the direct interval and a mean-value enclosure about the box center with interval derivatives. When the covariance denominator \(S\) touches zero it falls back to \(\Gamma\le a^2/2\). Splitting every unverified box yields a finite sign proof. The single flipped-spin symmetry gives the same result at negative overlaps.

[증명] For fixed feasible \(q,A,C\) with \(S>0\), \(F(m)\) is concave in \(m\). With \(r=\sqrt v,\ m_*=1.51\), its derivative at \(m_*\) is
\[
 d_m=r qA/Q-(\mu_d-a)K/S .
\]
Thus \(F(m)\le F(m_*)+(1.51-1.5056)\max(0,-d_m)\) throughout the translated interval. Each macro box uses an outward bound for this correction. When the denominator might vanish and the constant upper for \(\Gamma\) is used, differentiate only \(B_0\). The support check uses the constant \(m-b=1.455\). [Translated checker](translation_box.py)

[구간산술 인증] At \(e=.755\), 50 adjacent slabs have 56,641 accepted leaves and 113,232 total nodes. A different checker clears the positive covariance and Gram denominators and bounds the resulting polynomial sign with a different coordinate bisection order. It independently confirms strict negativity in 379,254 nodes, using the same directed log integrals. For the translated interval the tangent covering uses 113,346 nodes. Changing the required fixed-energy upper to \(-.001\) at \(q=.89\) fails at a computed box. The input interval list and endpoint adjacency are asserted. The ordinary and alternate macro checks start each slab from the full feasible square. [Macro checker](global_box.py) · [Polynomial checker](recheck.py) · [Ledger](ledger-098.log)

Run the following from this directory with Python, NumPy, SciPy and python-flint. Use Python's no-bytecode flag for an immutable replay.

    python -B single.py
    python -B check_integrals.py
    python -B ledger.py .98 replay
    python -B translation_box.py 1.5056 .98
    python -B plane_integrals.py 0.89

The slab ledgers in this directory name all entropy banks used. Each bank has a plane coefficient table and a directed log-integral table. The last command regenerates one such table on standard output; change its argument to regenerate any listed bank. The adaptive cover logs also record proposals that required subdivision.
