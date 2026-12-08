# Amplifying an exponentially rare population spread over spin directions

[증명] Let \(u_x=x/\sqrt n\). Suppose that with probability at least \(\exp[-C_n n]\) a hollow SK matrix has a population \(\mathcal S\) at margin \(b>0\) in a shrinking window about \(e\). It suffices that on this event there be a probability law \(\pi\) on the population with
\[
  \max_x\pi(x)\le e^{-n(J-o(1))},\qquad
  \|M_\pi\|_{\rm op}\le r_n,\quad M_\pi=\sum_x\pi(x)u_xu_x^\top,
  \qquad (C_n+n^{-1/2})r_n\to0.
\]
Then the local typical exponent for stable spins at \(e\) is at least \(J\). All bounds in the premise are deterministic sequences and the event is measurable. The condition permits \(C_n\) bounded away from zero when \(r_n\to0\). A sufficient observable for such spread is \(E_{\pi\otimes\pi}q_{12}^2=o(1)\), since this equals \(\operatorname{tr} M_\pi^2\) and bounds the square of its operator norm. For growing \(C_n\) the displayed product condition must still be checked.

[증명] In standardized Gaussian upper-triangle coordinates the distance to the good event has mean at most \(\sqrt{2nC_n}\). Concentration bounds the distance typically by this mean plus \(n^{1/4}\). Thus a typical matrix \(A\) admits a good matrix \(A'\) at squared Frobenius distance at most \(O(C_n+n^{-1/2})\). Distance infima can be approximated within an additive \(o(1)\) in standardized coordinates. For every such choice,
\[
 E_\pi\|(A-A')u_x\|^2
 =\operatorname{tr}((A-A')^\top(A-A')M_\pi)
 \le\|A-A'\|_F^2 r_n=o(1).
\]
Choose a deterministic \(\epsilon_n\downarrow0\) slowly enough. A fraction \(1-o(1)\) of the \(\pi\)-mass satisfies \(\|(A-A')u_x\|\le\epsilon_n\); this includes \(\exp[n(J-o(1))]\) distinct seeds by the point-mass bound. The same comparison applies if the seed matrices are full GOE, after adding the typical diagonal contribution in *operator* norm to each of these individual bounds.

[증명] The [local repair inequality](AMPLIFICATION.md) only uses the perturbation acting on the individual seed vector: on a flip set of relative size \(u\), the field sum changes by at most \(n\epsilon_n\sqrt u\) by Cauchy-Schwarz. Its energy per spin changes by at most \(\epsilon_n/2\). The typical small principal norm estimate applies at one fixed radius to all seeds. Maximize in each ball and count the \(\exp[o(n)]\) possible preimages as in the stated repair proof. This gives the typical lower without controlling the full perturbation in operator norm. At \(r_n=1\) the premise specializes to the earlier \(\exp[-o(n)]\) amplification.

[증명] A finite-population formulation is sometimes more convenient. For each \(k\), suppose an event of cost at most \(C_k n+o_k(n)\) contains \(k\) equally weighted populations, each with maximum point mass \(e^{-n(J-o_k(1))}\) and cross-population squared overlap at most \(\eta_k\) on average. The mixed mean square overlap is at most \(1/k+\eta_k\) for the uniform mixture of these laws. If \(C_k\sqrt{1/k+\eta_k}\to0\) as \(k\to\infty\), slow diagonalization yields the premise above, retaining the same positive margin. This identifies an extra quantitative requirement for using clusters to handle a positive ordinary pair excess. A fixed overlap shell with a positive second-moment excess does not itself verify it. The .758 coupled-law test and the all-depth upper describe the obstruction at two different levels. [Candidate obstruction](../e758-middle/certificate.log) · [Forced overlap within a sector](../band-sectors/PROOF.md)
