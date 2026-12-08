# Finite-length sloping terminal profiles for the Jacobi cost

[증명] The \(L\gg s^{-3/2}\) requirement in [the action identity](ACTION.md) is specific to terminating in a single changed cell. A tail whose coefficients vary over multiple cells can approach the same one-state cubic coefficient using \(L=\lfloor M/s\rfloor\) for increasingly large fixed \(M\), taking \(s\downarrow0\) before \(M\uparrow\infty\).

Let \(M\ge2\), and let \(F:[0,M]\to[0,1]\) be continuous, piecewise \(C^2\) with finitely many breaks, \(F(0)=1,F(M)=0\). Set \(J=\lceil M/s\rceil\), \(r_j=s F((j-1)M/J)\) for \(j=1,\ldots,J+1\). For \(r=r_j,t=r_{j+1}\), put \(K=r-t+rt\) and set
\[
 a_j=-K/(2+t),\qquad b_j=1+a_j .
\]
Then \(b_j=(1+t)(1-a_j-r_j)\) identically. The last pivot is zero and the free continuation realizes \(r_1=s\); the coefficients stay positive where required for small \(s\). Here \(b_j\) denotes a squared bond. The initial spin \(m,v\) at \(s=v/(2-m)-1\) is in upper-edge contact, as in the action identity.

For fixed \(M\), \(a_j=-s^2(F^2-F')/2+o(s^2)\) off the finitely many kink cells, uniformly on the pieces. All cells have \(a_j=O_M(s^2)\); each kink cell therefore contributes \(O_M(s^4)\). The rate \(a_j^2/4+(b_j-1-\log b_j)/2=a_j^2/2+O(|a_j|^3)\). Summing and using the Riemann limit gives
\[
 \lim_{s\downarrow0}\frac{\mathrm{cost}}{s^3}
 =\frac18\int_0^M (F^2-F')^2\,dx
 =\frac16+\frac18\int_0^M (F'+F^2)^2\,dx .
\]
The endpoint term follows by integrating \(F^2 F'\). In particular take \(F(x)=1/(1+x)\) on \([0,M/2]\) and interpolate linearly from \(1/(1+M/2)\) to zero on \([M/2,M]\). The residual in the integral vanishes on the initial half and is bounded by \(8/M^2\) on the rest. Thus the normalized cost is at most \(1/6+4/M^3\). The matching lower \(1/6\) follows either from this integral or the discrete action identity. This construction proves an energy-independent limiting statement for the one-state tilted history. It does not bound its joint count at nonzero overlaps.

[추측] At \(q\) of order \(s\) the previously tested long, abruptly terminated optimal history had positive pair excess of order \(s^4\). The extra single-state cost of a fixed sloping terminal profile is of order \(s^3/M^3\). This is large enough in magnitude to affect that comparison for each fixed \(M\). Its effect on the pair rate can have either sign without a separate calculation. A test of a sharp cubic coefficient should vary \(M\) after the energy limit and retain the signed two-copy tail under the rank-one edge moment perturbations. [Obstruction for an abrupt termination](../chain-curvature/QUARTIC.md)
