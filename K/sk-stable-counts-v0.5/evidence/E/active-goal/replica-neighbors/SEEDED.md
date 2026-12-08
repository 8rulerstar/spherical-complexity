# A stable seed inside a coupled SK pressure

[증명 / 구간산술 인증] On the local stable count, the upper bounds at \(e=.760,.762,.763\) are respectively **.025233671680, .013000876316 and .003560241863**. At .760 the scalar pressure alone gives .025278208135. Adding a weak-field decoder gives .025248665679, and including eight leaves about the decoded reference gives the stated .025233671680. At .762 and .763 the decoder supplies the stated improvement over the scalar pressure. These are upper bounds on the typical exponents. [Directed endpoints](refined-decoder.log) · [Independent recurrence](endpoint-replay.log)

## The energy and entropy of seeded replicas

[증명] Work in the hollow SK matrix \(A\) at \(\|A\|\le K=2.001\). Use \(H(x)=x^\top Ax/2\) and \(h_i=x_i(Ax)_i\). Draw \(X\) uniformly from a nonempty stable class at depth \(e\) in a narrow window. Make \(k\) conditionally independent auxiliary spins \(Y^a\) by independently flipping coordinate \(i\) with probability \(p_i=p_i(X)\). Keep \(Y^0=X\) inside the vector spin. Writing \(\langle\cdot\rangle_i=n^{-1}\sum_i(\cdot)\), \(f=\langle p_i\rangle_i,\ u=\langle p_i^2\rangle_i,\ X_p=(p_iX_i)_i\), we have
\[
 H(Y^0,\ldots,Y^k)=\log N+nk\,E\langle H_2(p_i)\rangle_i,
 \qquad E[H(Y^a)\mid X]/n=H(X)/n-2\langle h_ip_i\rangle_i+
                         2X_p^\top A X_p/n .
\]
Here \(H(Y^0,\ldots,Y^k)\) is Shannon entropy. Hollowness removes the diagonal correction from the second identity. Its last term is at least \(-2Ku\). The mean off-diagonal self-overlaps of the vector spin are \(D_{0a}=1-2f,\ D_{ab}=1-4f+4u\) for distinct positive indices. Refine the seed count into small bins of its auxiliary scalar statistics. Taking independent products over sites gives exponential concentration of these overlaps conditionally on every seed in a bin. Discarding failed overlap windows costs \(o(n)\) in entropy because the sample space has size at most \(2^{n(k+1)}\) and the discarded probability tends to zero. It also costs \(o(n)\) in mean energy by the operator-norm bound. Thus the entropy variational principle bounds \(\log N/n\) by the constrained vector pressure minus its expected energy density and conditional entropy. No estimator of the flips is required in this argument.

[증명] For inverse temperatures \(b_0\ge0\) on the seed and \(b\ge0\) on each auxiliary, write \(B=b_0+kb\). The covariance divided by \(n\) of the vector Hamiltonian is \(\frac12\sum_{ij}b_i b_j R_{ij}^2+O(n^{-1})\). An independent common diagonal Gaussian restores exact covariance without changing the limiting pressure. In the all-index normalization of the vector theorem use \(\beta_2(i)=b_i/\sqrt2\) and the uniform single-site measure on signs, adding \((k+1)\log2\) to pass to counting measure. Its discrete Guerra upper and Gaussian concentration apply at fixed overlap windows, followed by shrinking widths. [Panchenko, Lemma 2 and equations (25), (26), (45)](https://arxiv.org/pdf/1512.04441#page=9)

## An explicitly evaluable matrix path

[증명] Start with a scalar temperature-\(B\) path on \(0=q_0<\cdots<q_J=Q<1\), with physical masses \(\gamma_j\) and probability masses \(x_j=\gamma_j/B\in(0,1)\), followed by mass one on \([Q,1]\). Lift each matrix to \(q_j\mathbf1\mathbf1^\top\) and make the terminal jump to \(D\). The condition \(kf<1-Q\) suffices for positive semidefiniteness of the jump. Indeed the difference subspace among auxiliaries has eigenvalue \(4(f-u)\ge0\). After division by \(k\), the determinant on the remaining two-dimensional block is
\[
 4\{(1-Q)[f/k+(1-1/k)u]-f^2\}>0.
\]
At \(k=1\) this is the usual \(f<1-Q\) condition. Matrices in sufficiently small interior windows cause no problem, or one can apply the stated matrix-constraint upper at the fixed limiting statistics.

[증명] For a terminal \(G(h)\) at \(Q\), write \({\cal R}(G)\) for the one-dimensional successive transforms \(F(h)\mapsto x_j^{-1}\log E\exp[x_j F(h+\sqrt{q_{j+1}-q_j}\,Z)]\), evaluated at zero. Define
\[
 {\cal P}(G)={\cal R}(G)+B^2(1-Q)^2/4
                  -\tfrac B4\sum_j\gamma_j(q_{j+1}^2-q_j^2).
\]
For \(C(h)=\log[2\cosh(Bh)]\) this is the ordinary scalar trial pressure. In the coupled last step the Gaussian covariance between fields \(i,j\) is \(b_i b_j(D_{ij}-Q)\). Choose \(\lambda_{0a}=-b_0b(D_{0a}-Q)-\frac12\log z,\ \lambda_{ab}=-b^2(D_{ab}-Q)\) for \(a,b>0\) distinct and \(z>0\). Integrating the terminal Gaussian before the spin sum cancels the off-diagonal interactions except a weight \(z\) for every auxiliary disagreeing with the seed. The scalar terminal is
\[
 G_z(h)=\log\left[\sum_{j=0}^k {k\choose j}z^j\,2\cosh((B-2jb)h)\right].
\]
Subtracting the Lagrange target and the terminal matrix path action from the Gaussian normalization, each unordered pair \(i,j\) contributes \(-b_i b_j(1-D_{ij})((1+D_{ij})/2-Q)\), in addition to its fugacity. Thus the resulting constrained pressure upper is
\[
 {\cal P}(G_z)-kf\log z-2kf b_0b(1-f-Q)
       -2{k\choose2}g b^2(1-g-Q),\qquad g=2(f-u).
\]
All matrices below the terminal jump have rank one, so their scalar action uses the total \(B\). The sign and normalization of the mixed contribution have been tested by independently integrating two Gaussian increments and explicitly summing the four signs when \(k=1\). Deleting the mixed term fails this comparison. [Direct Gaussian test](terminal_check.py) · [Output](terminal.log)

## Using the field profile without guessing the seed law

[증명] Write \(T_i=e^{-2b h_i}\) and \(L_X=\langle T_i\rangle_i\). Stable fields ensure \(0\le T_i\le1\). In the class \(L_X\ge L_0>0\), choose
\[
            p_i=fT_i/L_X,\qquad 0<f<L_0 .
\]
This gives exactly the chosen average \(f\) for every seed, and \(u\le f^2/L_0\). The inequality \(-(1-p)\log(1-p)\ge p-p^2/[2(1-p)]\), obtained by expansion, gives the uniform entropy-energy comparison
\[
 2b\langle h_i p_i\rangle_i-\langle H_2(p_i)\rangle_i
 \le f\log(f/L_0)-f+\frac{u}{2(1-f/L_0)}.
\]
For \(2f<(1-Q)/2\), replace \(g\) in the negative quadratic correction by its lower bound \(g_0=2(f-f^2/L_0)\), using monotonicity of \(g(1-Q-g)\) there. The two comparisons yield for the rich stable class the displayed vector pressure upper minus \(Be\), plus
\[
        k\left[f\log(f/L_0)-f+
          \left(2bK+\frac1{2(1-f/L_0)}\right)f^2/L_0\right].
\]

[증명] In the complementary class \(L_X\le L_0\), use the one-state field and spectral supporting trial at the same depth. Denote its positive truncated normal by \(\mu\), its upper value by \(U_{\rm supp}\), and \(m=2e\). At \(v\le2(2-m)\), the resulting class upper is
\[
       U_{\rm supp}+\log E_\mu\exp[\alpha(H-m)+s(L_0-e^{-2bH})],
                  \qquad \alpha\in\mathbb R,\ s\ge0 .
\]
On the deficient class with the mean shell this added multiplier is at least \(\exp(-o(n))\); the conditional spectral upper is unchanged. The finite tilt on the capped variance branch gives a negative exponent at .760. Coupling to full GOE for the spectral calculation just relaxes the cutoff and the empirical function by \(o(1)\) on its bounded-below domain, before restoring zero margin. This gives a bound on the full count by taking the larger of the two class bounds and zero. [Scalar spectral trial](../spectral/PROOF.md) · [Supporting-field calculation](../energy-neighbors/PROOF.md)

## Certificates, independent calculations and limits

[구간산술 인증] At .760 the three-layer check gives a joint upper .025517349815 and the scalar trial lower .025518966781. The eleven-layer two-replica check gives .025278999977 and scalar lower .025279959406. For seven auxiliaries use \(b=.13B,\ f=.0001622714,\ L_0=.2006809,\ z=.0005667622\). The rich and deficient bounds are .025274703241 and .025268064404. Against the lower enclosure for the *same* scalar trial this verifies a vector-specific gain greater than .00000525. The eight-replica trial rejects the stricter .025274 ceiling at its rich-class lower endpoint. This last control concerns the test value. [Two-replica program](certify.py) · [Seven-auxiliary test](multiple.py) · [Output](multiple.log)

[구간산술 인증] All printed vector values use the direct nonnegative convolution enclosure with mesh \(1/710\), Gaussian tails, analytic midpoint remainders and rounding guards from the [thermal quadrature](../ground-lower/GROUND-CEILING.md). The terminal in physical units is \(G_z/B\). It is convex and 1-Lipschitz because it is a positive sum of exponentials with slopes bounded by \(B\) inside a scaled logarithm. Its gap over \(|h|\) is at most \(B^{-1}\log[2(1+z)^k]\). The analytic remainder at the last recursion applies: it can be written as \(B^{-1}\log E\exp[B\widetilde G(h+Z)]\) with variance one, after multiplying the coefficient of each terminal exponential of slope \(c\) by \(e^{-c^2/2}\) in the definition of \(\widetilde G\). The resulting terminal is still convex and 1-Lipschitz. The max-norm convolution error is carried through every level. For the deficient class expand \(\exp[-s e^{-2bH}]\) through even degree 16 and odd degree 17. Taylor's integral remainder signs bracket the true function pointwise for \(H\ge0\). Every resulting Laplace moment is an explicit ratio of positive-truncated Gaussian CDFs evaluated in Arb. The capped-branch sign, class inequalities and shifted threshold have assertions.

[구간산술 인증] The eleven- and twelve-layer paths reuse the breakpoints of the [sixteen-level ground trial](../ground-ceiling/trial-16.csv), stopping at .94264 and .97005 and scaling its retained \(\gamma\)'s by 1.00283 and 1.00138, respectively. The terminal inverse temperatures are 5.30544 and 7.41726. With the separate [weak-field decoder](../energy-neighbors/PROOF.md), both old deficient-class cutoffs were above the improved pressure, so the field intervals, counts and flip probabilities were reoptimized. At .760 the rich debit is .00002957719820 and the deficient upper is .0252504817983. At .762 they are .00000863510265 and .0130031276665. The larger class bound gives the two decoder results at the top of this note. Both are checked against the actual scalar interval, not an estimated pressure. [Parameters and assertions](decoder.py) · [Output](decoder.log)

[수치만] The [independent FFT recursion](trials.py) and local path search give scalar values .02528007933 and .01301193031. The [multiple-replica scan](multigate.py) gives .02527458 for the seven-auxiliary test before directed integration. Trials at .762 and .763 found a smaller departure of the rich-class pressure for several would-be seed laws, while the deficient-class upper was too high to cover the full count. The one- and simultaneous-multiplier [deficiency search](deficient.py) gave gains of about .00695 and .01221 in the mean-fixed row divergence at those depths. Neither supplies a vector-specific improvement of the reported full-count bound there. The reverse decoder in isolation gives a stronger bound than either tagged-seed-only vector test at .760.

    python -B certify.py
    python -B multiple.py
    python -B decoder.py
    python -B terminal_check.py
    python -B trials.py
    python -B multigate.py

## A decoded reference shared by seven leaves

[증명] The following construction keeps the stable seed in the entropy accounting and places a recoverable neighbor in the vector pressure. In the class rich in the specified weak-field interval, choose its decoder set \(W\) of size \(\lfloor\theta n\rfloor\). Write \(d_i=p_0\mathbf1_{i\in W}\) for its flip probabilities. Given \(X\), produce \(Y^0=X\cdot T^0\) by the weak-field channel, with \(T^0_i=-1\) with probability \(d_i\). In the Laplace-rich class independently produce the \(k\) sign arrays \(T^a\) with flip probabilities \(p_i=f e^{-2bh_i(X)}/L_X\). Set \(Y^a=Y^0\cdot T^a\) for every \(a\ge1\). Conditional on \(X\), the mapping from the sign arrays to all \(Y^a\), including \(Y^0\), is a bijection. The conditional entropy is therefore \(\sum_i H_2(d_i)+k\sum_i H_2(p_i)\). Moreover \(H(X\mid Y^0,\ldots,Y^k)\le H(X\mid Y^0)\le nH_2(\delta)\) by the weak-field decoder. This recovers the seed entropy up to its actual decoding cost.

[증명] The vector overlaps remain \(D_{0a}=1-2f,\ D_{ab}=1-4f+4u\) in conditional mean because the common reference signs disappear from each coordinate product. The distinct leaves have independent sign arrays \(T^a\) before this shared multiplication. Each leaf's marginal flip probability relative to \(X\) is \(r_i=d_i+p_i-2d_ip_i\). Stability yields \(\langle h_ir_i\rangle_i\le\langle h_id_i\rangle_i+\langle h_ip_i\rangle_i\). Also \(r_i^2\le d_i^2+p_i^2+2d_ip_i\). Applying the same hollow-matrix energy calculation to the reference using \(d_i\) and the leaves using \(r_i\), the summed energy lower pays the decoder loss at the total temperature \(B\), the Laplace-channel loss at \(kb\), and a cross cost bounded above by
\[
        4Kkb\langle d_i p_i\rangle_i\le4Kkb\,\theta p_0 f/L_0 .
\]
The same matrix-pressure calculation therefore applies to the parameters of the clean reference. On the intersection of the two rich classes its upper is the clean-reference rich cap minus the decoder credit and plus this cross cost. In the complement take the larger of the two unconditional deficient-class uppers. Conditioning on the overlap windows is legitimate for this tree since the full site vectors remain independent across coordinates given \(X\).

[구간산술 인증] At \(e=.760\), take \(L_0=.200643,\theta=.03621,\ p_0=.000340615\), weak interval \([.351002,.537821]\), and the seven-auxiliary trial above. The decoder credit is above .00002955346161 and the cross cost below .00000038546074. The rich upper is .025245750405, the Laplace-deficient upper .025243448771, and the weak-interval-deficient upper .025234475399. The rich trial has directed lower .025245510554 and rejects the deliberately shifted .025245 cap. This checks the computed estimator. [Directed comparison](tree.py) · [Result](tree.log)

[수치만] A separate float computation using FFT-based positive kernels, real Gauss-Legendre integration of the deficient law and the rounded decoder parameters gives rich .02524563047918. Direct enumeration of 4,096 conditional flip tuples on four spins checks the entropy, all auxiliary energies and both kinds of overlaps. Treating the reference noise as independent for each leaf fails the finite overlap test. [Independent computation](tree_replay.py) · [Result](tree-replay.log)

    python -B tree.py
    python -B tree_replay.py

## Optimizing the variance tilt for the deficient class

[증명 / 구간산술 인증] On the same eleven-layer scalar path, take eight leaves at \(b=B/8\) with a zero energy multiplier on the decoded reference. This still counts its choices and prescribes its overlaps. If a positive multiplier is preferred, obtain the zero case by continuity on a compact norm event. Use \(L_0=.211447,\ f=.0002521662,\ z=.0008504641\) and the same weak-field decoder as above. The original scalar supporting tilt can be optimized for the missing-Laplace class. Choose the spectral contact \(u=.2789214\), the field linear tilt \(\ell=1.3803347\), and the Laplace multiplier \(s=.7965575\). The base precision becomes \(1+u^2/[(1+u)(2-m)]\). The deficient comparison integrates only \(e^{-s e^{-2bH}}\) under that particular tilted normal and adds \(sL_0\); the same spectral supporting-line bound supplies its normalizing factor. The capped variance branch remains covered by the previous negative trial. This change affects the deficient class alone.

[구간산술 인증] The eight-auxiliary clean-reference upper is .025264921300. The fully coupled rich upper is .025235992444 after a decoder credit above .00002955346161 and a cross cost below .00000062460597. The two deficient upper bounds are .025232955792 and .025234475399. The rich lower enclosure exceeds .025235752593 and rejects a .0252355 cap for the same calculation. Independent real parameter and transform calculations place the rich trial near .02523587. [Directed program](sharp_tree.py) · [All three classes](sharp-tree.log) · [Independent trial and optimization](tree-opt.log)

    python -B sharp_tree.py

## Longer scalar paths and the eight-leaf comparison

[증명 / 구간산술 인증] Use the left and right breakpoints of the [ground trial](../ground-ceiling/trial-22.csv) up to \(Q\), with each retained right endpoint truncated at \(Q\). On its interval \([l,r]\), replace the original tabulated value by \(\gamma_j=\gamma^{\rm tab}_j[s+\ell((l+r)/2-.65)]+\delta\). The scalar top mass is one at inverse temperature \(B\). The path remains nondecreasing.

| Depth | Number of retained intervals | \(B\) | \(Q\) | \(s\) | \(\ell\) | \(\delta\) | Scalar upper | Stable upper |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| .760 | 15 | 5.30596 | .943349 | .986079 | .072327 | .013496 | .025278208135 | .025233671680 |
| .762 | 17 | 7.42227 | .970560 | .988491 | .047981 | .010006 | .013009492186 | .013000876316 |
| .763 | 19 | 14.22215 | .99210435 | .992379 | .024758 | .006167 | .003560965979 | .003560241863 |

[구간산술 인증] The .760 trial has \(k=8,\ b=B/8,\ f=.0002521662,\ z=.0008504641,\ L_0=.211420\). The decoder uses the weak interval \([.351002,.537821]\), density \(\theta=.036202\) and flip probability \(p_0=.000340615\). The three class uppers are .025233671680 for the jointly rich class, .025230732816 for the Laplace-deficient class and .025231709441 for the weak-interval-deficient class. The decoder alone supplies a debit exceeding .00002954245514 compared with the scalar upper. At .762 the debit exceeds .00000861587007, and the weak-interval-deficient upper is .012993302015. At .763 these values are .00000072411534 and .003547830135. A lower endpoint of each evaluated rich trial rejects lowering its claimed upper to .025232, .012999 and .003559 respectively. This controls the estimator; the entropy can lie below these three shifted thresholds. [Directed arithmetic and altered caps](refined_decoder.py) · [Complete output](refined-decoder.log)

[증명] For a direct positive dot product of \(N=2r+1\) double-precision terms, the standard multiplication and positive addition model bounds relative roundoff by \(\gamma_{2N+2}=(2N+2)u/(1-(2N+2)u)\), \(u=2^{-53}\). Both sequential and pairwise accumulations satisfy this bound, including a fused multiply-add. Enclose each computed sum with the additional factor \(1\pm8(N+10)u\). The code checks \(N<10^5\) and that data and kernel entries are below \(10^9\). An underflow perturbation of at most \(2^{-1022}\) times these input bounds per product or addition, summed over \(N\) sites, lies below the additional absolute padding \(10^{-275}\). This also covers flushing a subnormal input to zero, given the checked upper on its other factor. The Gaussian integration tails and quadrature error are included separately at every level. The final pressure interval widths are below \(1.42\,10^{-9},2.02\,10^{-9},3.93\,10^{-9}\), respectively. The coarser implementation uses a uniform \(10^{-9}\) relative guard and an independent mesh. [Operation-count guard](tighter.py) · [Coarser enclosures](refined-bounds.log)

[수치만] The independent FFT recurrence and direct quadrature on the positive half line give .025233670972, .013000875309 and .003560239902 for the respective rich trials. The independent Laplace-deficiency integral at .760 gives .02523073281504. [Program](endpoint_replay.py) · [Output](endpoint-replay.log) · [Path search](refined-path.log)

    python -B refined_bounds.py
    python -B refined_decoder.py
    python -B endpoint_replay.py
