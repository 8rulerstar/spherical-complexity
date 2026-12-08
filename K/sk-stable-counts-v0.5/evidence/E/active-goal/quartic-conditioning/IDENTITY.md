# The upper-edge pair quartic and the angular fourth cumulant

[증명] Suppose the two centered single-field laws have variances \(v_i>0\) and belong to the regularity class of the [local row entropy expansion](../taper-row/PROOF.md). Write \(X_i=H_i-m_i\), set \(d_i=2-m_i,\ a_i=d_i/v_i\), and take independent draws of the two rows. Along the exact edge ray with overlap \(q\) and mixed raw spectral moments \(W_j=2^j q\), the signed row means are \(d_i q\) and the signed product is \(d_1d_2q\). The quartic coefficient of the spin, Gram-denominator and row factors together is
\[
 C_4=\frac{\kappa_1\kappa_2}{24},\qquad
 T_i=1+a_i X_i,\quad
 \kappa_i=E T_i^4-3(E T_i^2)^2.
\]
In particular for identical marginals \(C_4=\kappa^2/24\), where \(\kappa\) is the fourth cumulant of the fair symmetrization of \(T\). The signed-spectral log-determinant term is handled separately. The algebraic identity itself holds for any centered variables with finite fourth moments. Identifying the polynomial as a quartic *rate* also requires the row-saddle expansion or a justified feasible coupling. The small-charge converse for a varying unbounded row uses separate [clipping estimates](../optimal-edge-layer/PROOF.md).

## Factorization

[증명] Write \(u_i=E T_i^2,\ h_i=E T_i^3,\ j_i=E T_i^4\), so \(ET_i=1\). The signed linear score in the pair-saddle expansion is
\[
 B=a_1 X_1+a_2 X_2+a_1a_2 X_1X_2=T_1T_2-1 .
\]
The centered projection of \(B+B^2/2\) onto the pooled unsigned mean and variance coordinates in copy \(i\) is exactly \(\psi_i= u_{3-i}(T_i^2-u_i)/2\). Indeed \(B+B^2/2=((T_1T_2)^2-1)/2\), and conditioning this polynomial on one row and centering gives the stated expression, already in the span of \(X_i,X_i^2-v_i\). Therefore
\[
 I_{4}=\frac{E\psi_1^2+E\psi_2^2}{2}
       -\frac{EB^3}{6}-\frac{EB^4-3(EB^2)^2}{24}.
\]
For independent variables,
\[
 EB^2=u_1u_2-1,\quad EB^3=h_1h_2-3u_1u_2+2,\quad EB^4=j_1j_2-4h_1h_2+6u_1u_2-3.
\]
Inserting these expressions cancels all third-moment products and gives
\[
 24 I_4=6u_1^2u_2^2-2-(j_1-3u_1^2)(j_2-3u_2^2).
\]
The Gaussian reference for each row has the same \(u_i\), and \(E(1+a_iG_i)^4-3u_i^2=-2\) for \(G_i\sim N(0,v_i)\). The spin multiplicity and Gram denominator add \(q^4/6+O(q^6)\), which exactly cancels the Gaussian product \(4/24\). Hence \(1/6+I_{4,G}-I_{4,T}=\kappa_1\kappa_2/24\). On a ray tending to the edge ray the same coefficient follows by continuity whenever the row expansion is uniform.

[증명] The two-variable formula implies an additional relationship between the diagnostics for identical critical rows: the scalar-profile pair excess coefficient is twice the Hermite entropy cost detected by an upper-band direction, once the latter is expressed in powers of the edge mass \(p\). This uses the existing upper coefficient \(\kappa_c^2/48\) for the typical count's loss and the above coefficient \(\kappa_c^2/24\) for the feasible pair along \(q\), with their different normalizations specified. These constants do not identify the true next exponent. [Angular fourth-order comparison](../edge-coordinate/QUARTIC.md) · [Optimal regularization of the spectral layer](../optimal-edge-layer/PROOF.md)

[증명] A symbolic verifier evaluates the uncollected expressions for unequal independent moment symbols. An exact-rational law with unequal rows checks the same factorization by summing directly over all four possible atom pairs. It also rejects replacing the factor \(1/24\) by \(1/23\). Run `python -B identity.py` with python-flint. [Verifier](identity.py) · [Output](identity.log)
