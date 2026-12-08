# An edge-mass trial for an arbitrary finite Jacobi history

[증명] Let \(p_j\) be the monic orthogonal polynomials of the normalized scalar spectral law, with norm squares \(h_j\) and \(\phi_j=p_j(2)/\sqrt{h_j}\). The Jacobi data are \(a_0,\ldots,a_{n-1}\) and squared bonds \(b_0,\ldots,b_{n-1}\), \(b_j=h_{j+1}/h_j\). For \(n\ge2\) let \(C\) be their single-channel GOE rate \(\sum[a_j^2/4+(b_j-1-\log b_j)/2]\). Add a signed mass \(\ell\) at \(2\), then normalize by \(1+\ell\). Write \(K_j=\sum_{i=0}^j\phi_i^2\) and assume \(1+\ell>0,\ 1+\ell K_n>0\), so every moment Gram matrix through degree \(n\) stays positive. For negative \(\ell\) the assertion concerns the **finite** moment problem. The altered moments admit a positive extension by the Jacobi recurrence, even when the signed infinite law would lack positivity.

Put
\[
 A=1+\ell K_{n-1},\quad u=\ell\phi_{n-1}^2/A,\quad
 z=\ell\phi_n^2/A,\quad t=\ell p_n(2)p_{n-1}(2)/(h_{n-1}A),
 \quad b=b_{n-1}.
\]
Then the exact change is
\[
 C_\ell-C=\tfrac12\log(1+\ell)+t-\tfrac12bu
                 -\tfrac14t^2-\tfrac12\log(1+z).
\]

To derive it, the normalized monic norm changes to \(h'_j=h_j(1+\ell K_j)/[(1+\ell K_{j-1})(1+\ell)]\). This follows by subtracting from \(p_j\) its evaluation at 2 times \(\ell/(1+\ell K_{j-1})\) times the reproducing kernel of degrees below \(j\). This correction restores orthogonality for the perturbed moments. For the \(n\)-site truncation \(T\) the characteristic polynomial is \(p_n\), and
\[
 C=\tfrac14\operatorname{tr}T^2+b/2-n/2-\tfrac12\log h_n .
\]
The trace of \(T\) increases by \(t\) because its monic subleading coefficient decreases by \(t\). The next polynomial coefficient changes by \(t\sum_{j=0}^{n-2}a_j-\ell p_n(2)p_{n-2}(2)/(Ah_{n-2})\). Newton's identity and the Jacobi recurrence at 2 therefore give \(\Delta\operatorname{tr}T^2=4t+t^2-2bz\). The updated last squared bond is \(b(1+z)(1-u)\), and \(t^2=buz\). Combining these three identities gives the formula.

If the free continuation is in upper-edge contact, \(p_n(2)=b p_{n-1}(2)\) by the Schur complement. Hence \(t=z=bu\) and
\[
 C_\ell-C=\tfrac12\log(1+\ell)+\tfrac12[t-t^2/2-\log(1+t)],\qquad
 t=\frac{b\,\phi_{n-1}^2\ell}{1+\ell K_{n-1}}.
\]
The locations of the earlier perturbed cells enter through only two edge statistics in this trial. The formula includes the previously analyzed abrupt terminal cell. [Abrupt-tail comparison](../chain-curvature/QUARTIC.md)

## A finite-length smooth-end profile

[증명] Take the [sloping profile](TAPER.md), include the spin site \(a_0=m,\ b_0=v=d(1+s)\), \(d=2-m\to d_c>0\), and let \(n=J+1\) with \(J=\lceil M/s\rceil\), fixed \(M\). Then \(\phi_0=1\), \(\phi_1=d/\sqrt v\), and \(\phi_{j+1}/\phi_j=\sqrt{b_j}/(1+r_{j+1})\) for \(j\ge1\) by the edge recurrence and the constructed pivots. Since \(b_j=1+O_M(s^2)\), their products and Riemann sums imply
\[
 b_J\phi_J^2\longrightarrow a_M=d_c e^{-2\int_0^M F},\qquad
 s K_J\longrightarrow k_M=d_c\int_0^M e^{-2\int_0^x F}\,dx .
\]
Both limits are positive. Take \(q=sy\) with fixed \(0<|y|<1/k_M\). The two channels with exact signed cross moments \(W_j=q\,2^j\) have \(\ell=\pm q\); positivity through degree \(n\) holds for small \(s\). Relative to twice the product cost plus \(\frac12\log(1-q^2)\), their additional Gaussian cost, divided by \(s^3\), tends to
\[
 \frac{a_M^3 y^3}{6}\left\{\frac{1}{(1-k_M y)^3}
                          -\frac{1}{(1+k_M y)^3}\right\}>0 .
\]
This follows by expanding the exact terminal formula at the two \(t=O_M(s)\). The spin entropy and row-orientation terms for this exact signed trial, after the log part cancels, are \(O(q^4)\) for truncated Gaussian rows with these marginal moments. The quadratic cancellation on this trial follows by taking the relative-entropy quadratic forms for the Gaussian and truncated row laws on the signed mean and product constraints. The matching variances give the same quadratic form at zero, and \(H_2((1+q)/2)-\log2-\tfrac12\log(1-q^2)=O(q^4)\). The row quartic Taylor coefficients stay bounded here; the moment Hessians use only this fixed-dimensional positive-variance row family. [Row calculation](../chain-curvature/QUARTIC.md)

Thus the sloping profile suppresses this specified pair at \(q\) of order \(s\), and its single-state cubic cost tends to the spectral coefficient when \(M\to\infty\) afterwards. The supremum over other signed cross moments can be larger. In particular this computation alone gives neither a bounded second-moment ratio nor a sharp coefficient for the typical count.

[증명] The independent check reconstructs every updated recurrence from the raw moments using exact rational arithmetic at 32 signed test inputs, both on and off contact. Reversing the sign of the quadratic term fails at each input. [Implementation](uvarov.py) · [Output](uvarov.log)
