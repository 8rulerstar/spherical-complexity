# Exact Jacobi cost for the upper spectral edge

[증명] Let \(g_j\) be the tail resolvent at 2 of a Jacobi matrix continued by a free semicircle tail. Write \(r_j=1/g_j-1\), \(a_j\) for its diagonal and \(b_j>0\) for its next squared off-diagonal entry (not its square root). If the successive Schur pivots exist and \(r_j,r_{j+1}>-1\), they satisfy
\[
 r_j=1-a_j-b_j/(1+r_{j+1}).
\]
The GOE log cost of a fixed displacement of these two coordinates per spin is \(a_j^2/4+(b_j-1-\log b_j)/2\), since their one-state laws are an independent normal and scaled chi-square. This expression concerns each fixed number of coordinates as \(n\to\infty\). Write
\[
 f(s)=\tfrac12[\log(1+s)-s+s^2/2].
\]
For \(s=r_j,\ t=r_{j+1},\ a=a_j,\ b=b_j,\ B=b(1+s)/(1+t)\), direct substitution gives the identity
\[
 \frac{a^2}{4}+\frac{b-1-\log b}{2}+f(t)-f(s)
  =\frac{(t-a-s)^2}{4}+\frac{B-1-\log B}{2}\ \ge0 .
\]
Indeed \(b=(1+t)(1-a-s)\), so \(B=1-s^2-a(1+s)\). The logarithms combine, and completing the single square gives the right hand side. Equality holds exactly when
\[
 t=\frac{s}{1+s},\qquad a=-\frac{s^2}{1+s},\qquad b=1-t^2 .
\]
For any initial \(0<s=r_1<1\), iteration therefore gives
\[
 r_j=\frac{s}{1+(j-1)s},\qquad a_j=r_{j+1}-r_j,\qquad b_j=1-r_{j+1}^2.
\]
The sum of the costs of the initial \(L\) cells equals \(f(s)-f(r_{L+1})\). For a free continuation at \(L+1\), replace the final cell at \(L\) by \(a_L=-r_L,\ b_L=1\). The edge recursion now gives exactly \(r_1=s\) and the total cost is \(f(s)-f(r_L)+r_L^2/4\downarrow f(s)\) for \(s\in(0,1)\). Conversely the identity shows that any finite free continuation satisfying this same pivot constraint costs at least \(f(s)\). Hence this is the infimum over such finite Jacobi histories, and \(f(s)=s^3/6+O(s^4)\).

[증명] Here \(s=v/(2-m)-1\) is the excess of the one-state field variance relative to the edge threshold. All the denominators in the constructed continuation are positive. The initial spin Schur complement vanishes at 2: \(2-m-v g_1=0\). For every real \(z>2\), positivity of the tail pivots persists since \(z-\langle h,(z-A)^{-1}h\rangle\) is increasing on an interval above the spectrum, by induction from the free end. Thus the constructed tail saturates the upper spectral threshold without an eigenvalue above 2. In the infinite profile the infimum equals the angular cost from the independent spectral-measure computation; this equality is at the level of one-state Gaussian entropy.

[증명] To approach its cubic coefficient *while* \(s\downarrow0\) with the simple terminal cell one needs \(r_L^2=o(s^3)\), for instance \(L\gg s^{-3/2}\). The finite-depth second moment has constants depending on \(L\) and proves its small-overlap comparison only in a neighborhood depending on \(L\). This construction alone supplies no quenched lower at the cubic scale. It provides explicit trial coefficients and a concrete depth regime at which the two-replica comparison must be tested. [Angular upper](../spectral/PROOF.md) · [Fixed-depth lower](../krylov-chain/PROOF.md)
