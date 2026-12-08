# Amplification from subexponential probability with a positive stability margin

[증명] For hollow Gaussian SK let \(A_{ij}=g_{ij}/\sqrt n\), \(H_A(x)=x^\top Ax/2\), \(h_i^A(x)=x_i(Ax)_i\). Suppose that along all sizes, with probability at least \(\exp[-o(n)]\), a Gaussian SK sample has \(\exp[n(J-o(1))]\) distinct spins with \(\min_i h_i\ge b>0\) and energies per site in a shrinking interval about \(e\). Then in a typical sample, in each fixed open interval about \(e\), there are at least \(\exp[n(J-o(1))]\) spins stable for the original matrix. The premise may use full GOE and additional arbitrary gates, including gates depending discontinuously on the matrix. The conclusion applies to the hollow matrix. There is no need to match second-moment prefactors for this implication.

## Typical matrix near the event

[증명] Work in standard Gaussian coordinates for the independent entries, with the GOE diagonal scaled by \(\sqrt{2/n}\) if present. Euclidean distance \(D_n\) to the event is 1-Lipschitz. The standard Gaussian lower concentration bound \(\Pr(D_n\le E D_n-t)\le e^{-t^2/2}\), applied at \(t=E D_n\), gives \(E D_n\le\sqrt{2\log(1/\Pr(\mathrm{event}))}=o(\sqrt n)\). Markov, or the upper concentration bound, gives \(D_n=o_{\mathbb P}(\sqrt n)\). The matrix Frobenius distance is exactly \(\sqrt{2/n}\) times the Euclidean entry distance. Thus with probability tending to one there is a matrix \(A'\) in this event at operator distance \(t_n=o(1)\) from the typical matrix \(A\); one can use deterministic tolerances tending to zero sufficiently slowly and approximate the distance infimum. When \(A'\) comes from full GOE, take \(A\) to be the hollow part of the typical full matrix. The additional distance is at most \(\max_i|A_{ii}^{\rm full}|=o_{\mathbb P}(1)\), discarded once on the typical side. [Boucheron, Lugosi and Massart, Theorem 5.6](https://academic.oup.com/book/26549) 

[증명] For every fixed sufficiently small \(0<\delta<1/2\), with high probability the operator norm of every principal submatrix of \(A\) of size at most \(\delta n\) is at most
\[
 L_\delta=6\sqrt{H_2(\delta)+\delta\log9}.
\]
To see this it suffices to consider supports of size \(k=\lfloor\delta n\rfloor\), by enlargement. A \(1/4\)-net on the unit sphere on each support has at most \(9^k\) elements. A fixed unit vector's quadratic form is centered Gaussian with variance at most \(2/n\); its absolute upper tail at \(s\) is at most \(2e^{-ns^2/4}\). The norm of a real symmetric matrix is at most twice the net maximum. Use the union of \(\binom nk\) nets at \(s=L_\delta/2\); the exponential gap is positive since \(36/16>1\). In particular choose \(\delta\) fixed so that \(L_\delta<b/2\). This event is common to every putative seed spin and does not depend on the matrix selection.

## Repair and multiplicity

[증명] For a seed \(x\) with all fields at least \(b\) in \(A'\), let \(S\) be a flip set of size \(un\le\delta n\). With \(x_S\) denoting the signed vector supported on \(S\),
\[
 \frac{H_A(x^S)-H_A(x)}n
 =-\frac2n\sum_{i\in S}h_i^A(x)+\frac2n x_S^\top A_{SS}x_S
 \le -2(b-L_\delta)u+2t_n\sqrt u
 \le -bu+2t_n\sqrt u .
\]
Cauchy-Schwarz bounds the discrepancy of the field sum since \(\|(A-A')x\|\le t_n\sqrt n\). For large \(n\) this upper is negative on \(u=k/n\). A maximizer \(y\) of \(H_A\) over the ball about \(x\) of radius \(k\) is interior. Every single-spin neighbor is therefore in the ball and \(y\) is stable. Its normalized energy is between \(H_A(x)/n\) and \(H_A(x)/n+t_n^2/b\). Moreover its distance from \(x\) is at most \(4t_n^2 n/b^2\), by nonnegativity of the improvement. The seed energy moves by at most \(t_n/2\) between matrices. Assigning a maximizer to each seed, any one output has at most \(\sum_{j\le 4t_n^2n/b^2}\binom nj=\exp[o(n)]\) preimages. Taking the size limit gives the stated count and energy control.

[증명] Consequently a raw moment ratio \(\exp[o(n)]\) suffices for this positive-margin construction. More generally, if the shrinking-window limiting moments obey \(\lim_{\eta\downarrow0}\liminf_n n^{-1}\log E Y_{n,\eta}\ge J\), \(\lim_{\eta\downarrow0}\limsup_n n^{-1}\log E Y_{n,\eta}^2\le2J\), choose deterministic gate widths shrinking sufficiently slowly (and retain the same \(b>0\)). Paley-Zygmund with threshold half the mean gives the premise on that sequence. The argument controls the output at margin zero. A uniform positive input margin and an open target energy window are essential here.
