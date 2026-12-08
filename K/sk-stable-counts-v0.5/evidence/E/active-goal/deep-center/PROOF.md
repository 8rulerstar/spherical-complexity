# A positive local count through depth .755

[증명] [구간산술 인증] In the hollow, zero-margin Gaussian SK model, for every fixed \(e\in[.7528,.755]\) and open interval \(I\) containing \(e\),
\[
 \lim_{n\to\infty}\Pr\left[\frac1n\log Y_n(0,I)>
                 J_*+.755^2-e^2-\epsilon\right]=1
 \quad(\epsilon>0),\qquad
 .00148055824752<J_*<.00148055824768 .
\]
Combined with the [earlier interval](../strong-lower/PROOF.md), the positive lower extends continuously from the critical depth in the sense of coverage. This is a lower bound on the unrestricted count. It does not give the actual exponent at .755.

[증명] Use the [quartic one-site law and Rayleigh gate](../deep-lower/PROOF.md) at .755. Translate its row variable by \(2(e-.755)\), including both endpoints of its support, and leave its centered moments, variance and diagonal Rayleigh target \(a=-.139\) fixed. Require the empirical row distribution also to approach this translated law in the topology of weak convergence, inside the fixed compact interval. This retains the one-state annealed rate by the product change of density and law of large numbers. The raw rate equals the field entropy minus \(v/2+e^2\), plus the same normalization and Rayleigh cost, so the change of depth contributes \(.755^2-e^2\). Every gate retains a positive row margin at least .0506. The [one-column integral](../deep-lower/single.log) uses two directed quadratures.

[증명] Compare the two-state exponent with twice this one-state rate. On a compact interior overlap interval the expression is at most \(B_0+\Gamma-H\) maximized over the two sign-block empirical laws, where \(H=\sum_s f_sD(P_s\Vert\mu^{\otimes2})\), \(f_s=(1+sq)/2\), \(\mu\) is the one-body law and \(U,V\) are the centered, standardized row coordinates under the variational laws. The two signed observables are \(A=E[s(U+V)/2]\) and \(C=E[sUV]\). The [Gaussian-frame derivation](GAUSSIAN.md) gives \(B_0,\Gamma\) and the limiting moment bounds directly for raw counts on the symmetry hyperplane. The following inequalities also hold on the larger class satisfying only the one-body moment gates. Spin reversal reduces the overlap to \(q\ge0\).

## Homogeneous estimate at the independent pair

[증명] Drop the unsigned moment multipliers and use in the entropy variational inequality the signed test \(sW,\ W=A(U+V)+CUV\) with \(U,V\) iid under the reference. Its contribution to the log-moment penalty is at most \(E[\cosh W-1]+qE[\sinh W]\) by \(\log z\le z-1\). Since \(EW=0,\ EW^2=2A^2+C^2\), this gives an entropy lower \(A^2+C^2/2\) minus the remaining Taylor terms. Use a radial coordinate \(u=\max(q,|A|,|C|)\), \(q=uz,A=ux,C=uy\). The compact surveyed faces have \(z=1\), \(x=\pm1\) or \(y=\pm1\). They cover every nonzero triple. For \(M_j=EU^j\) the coefficient of \(x^i y^{k-i}\) in \(E[x(U+V)+yUV]^k/k!\) is
\[
 d_{ki}=\binom{k}{i}\sum_{j=0}^i\binom{i}{j}M_{k-i+j}M_{k-j}/k! .
\]
To upper-bound the entropy remainder divided by \(u^2\), factor one more \(u^2\) and sum \(|d_{ki}||x|^i|y|^{k-i}u^{k-4+(k\bmod2)}\), multiplied by \(z\) for odd \(k\), for \(3\le k<12\). Add the same degree-12 even term multiplied by \(\exp[u(2|x|M+|y|M^2)]\) where \(|U|\le M\). This is Taylor's exponential remainder applied before the sign average.

[증명] Write \(Q=1-u^2 z^2,\ k=x^2/Q,\ h=y+u^2zk,\ E_0=-2k+u^2k^2+h^2,\ N=mk+2\sqrt v\,x(h-z)/Q\). Exactly \(\Gamma/u^2=(a^2E_0+2a N-u^2 N^2)/[2(1+u^2 E_0)]\). The entropy and determinant combination \(H_2((1+q)/2)-\log2-\log Q/2\) is bounded by \(q^4/(6Q)\), since its \(q^{2j}\) coefficient is \((j-1)/(j(2j-1))\le1/6\) for \(j\ge2\). The remaining terms of \(B_0/u^2\) are
\[
 [-v z^2+m\sqrt v\,z x+v z y]/Q+v(1+u^2 z^2)x^2/(2Q^2).
\]
Subtract \(x^2+y^2/2\) and add the above entropy remainder. All expressions have regular limits at \(u=0\). Boxes with a zero denominator in an enclosure require subdivision until a strict certificate holds. On \(q\in[0,.04]\) and \(u\le .08\) the result is at most \(-.0001\) on all five faces, for the whole interval \(m\in[1.5056,1.51]\).

[증명] For the outer square \(\max(|A|,|C|)\ge .08\) one has \(H\ge A^2\) for each \(q\) since binary relative entropy bounds half the squared deviation of the sign's conditional mean from \(q\), applied to each coordinate separately. Likewise \(H\ge C^2/[2(1+E U^4)]\) by Hellinger and the reference independence. The residual Gram constraints discard \(K=A^2/Q>1\) or \(|C+qK|>1-K\). On boxes where neither entropy lower suffices, fix scalars \(i,j\), and apply \(H\ge2i A+j C-f_+\log E e^{W'}-f_-\log E e^{-W'}\), \(W'=i(U+V)+jUV\). The verification uses the same moment formula through degree 31 and the positive degree-32 error bound. Quantizing the trial coefficients affects only their choice; all tests are evaluated by outward arithmetic. The rational endpoints of each subdivision cover the parent exactly. Empirical moments through 32 are needed solely to integrate the fixed reference density; competing states here are required to match only four moments. The direct integration uses Gauss remainder with analytic Cauchy radius .4 on the bounded field interval.

[구간산술 인증] At the interval of energies the inner cover takes 88,969 nodes, 41,337 accepted leaves and 3,150 leaves outside \(q\le .04\). The eight outer rectangles take 548 nodes. For .755 alone the inner cover takes 83,009 nodes. A trial with \(a=0\) at the explicit scaled direction \(z=1,x=m\sqrt v/(2-v),y=v\) has positive central coefficient greater than .02564 and fails the same negative comparison. The replay also integrates both signed two-coordinate pressures directly at selected tilts and checks the Gaussian-block trace formula at different small overlaps. [Intervals](translated.log) · [Verifier](cover.py) · [Numerical replay](replay.log)

## All overlaps and amplification

[구간산술 인증] For \(q\in[.04,.98]\), the [entropy-plane cover](../deep-lower/MIDDLE.md) exhausts the two signed macrostates on each of 50 contiguous slabs. An independent evaluator clears the rational denominators. At \(q\in[.98,.9997]\), impose the tagged histogram and use the [conditional partner bound](../deep-cover/PROOF.md) on every bin. Its 5,199 boxes include the full allowed latent shift and mean, with analytic estimates outside the finite ranges. Keeping the width of the histogram neighborhood positive during the size limit, then reducing it, is sufficient for its continuous upper tests. The high-overlap transfer in that note accounts for the translation of the margin and the increasing one-state rate at smaller energies. Finally, at \(q\ge.9997\), \(H_2(.00015)<.001471<J_*\), so a tagged configuration times its entire Hamming ball already costs strictly less than the two independent counts. The largest possible value at \(q=0\) is the product exponent; the zero macro triple has \(\Gamma=B_0=0,\ H\ge0\). The overlapping closed covers include their endpoints.

[증명] Thus the shrinking-window limsup of the raw second moment is at most twice the one-state rate at each fixed depth, including sequences of overlaps tending to zero and either endpoint. The first-moment lower, Paley-Zygmund, Gaussian isoperimetry, and repair within a short Hamming ball yield the asserted high-probability count. No central bounded prefactor is required. The deterministic repair changes depth by \(o(1)\) and has \(\exp[o(n)]\) multiplicity. [Amplification and repair](AMPLIFICATION.md)

~~~sh
python -B active-goal/deep-center/cover.py inner outer translated control
python -B active-goal/deep-center/replay.py
~~~
