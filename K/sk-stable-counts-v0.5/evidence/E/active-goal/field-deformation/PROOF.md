# Varying a full field law while retaining its low moments

[증명] Let \(\mu\) be the physical row law on a compact positive interval with positive density. Choose a bounded real \(g\) orthogonal in \(L^2(\mu)\) to \(1,h,h^2\). Then \(d\mu_\epsilon=(1+\epsilon g)d\mu\), \(\rho=\|\epsilon g\|_\infty<1\), is a probability of exactly the same mean and variance. Hence at fixed signed macros \(A,C,q\) all the Gaussian field and two-bond costs in the existing pair comparisons stay fixed. The only change to the pair upper is in the entropy of its two rows. For a single trial its change at fixed energy and bonds is
\[
 J(\mu_\epsilon)-J(\mu)
   =-\epsilon\int g\log(d\mu/dh)\,d\mu
       -\int (1+\epsilon g)\log(1+\epsilon g)\,d\mu.
\]
In particular, if \(g\) is also orthogonal to the single-state log density, the loss is between zero and \(\epsilon^2 E_\mu g^2/[2(1-\rho)]\). This follows by integrating the second derivative \(1/(1+x)\) of \((1+x)\log(1+x)\); the linear term integrates to zero. For the sextic law the last orthogonality is a linear condition against the polynomial part of its log density.

[증명] Let \(w_s=(1+sq)/2\), \(s=\pm1\), and use a bounded common row potential \(c(h)\), a tilt \(\lambda\) on the signed moments and the symmetric moment vector \(T(x,y)=((U(x)+U(y))/2,U(x)U(y))\), \(U=(h-m)/\sqrt v\). Set \(dP_s=Z_s^{-1}\exp[c(x)+c(y)+s\lambda\cdot T]d\mu(x)d\mu(y)\). For any joint row laws in the two blocks with common marginal \(\mu\) after averaging the blocks, symmetry or equality of the two marginals separately gives the entropy lower
\[
             2E_\mu c+\lambda\cdot (A,C)-\sum_s w_s\log Z_s .
\]
This is just the nonnegativity of relative entropy on each sign block. Use the same fixed trial functions after changing the marginal law. The change in the resulting **upper** on pair excess at those macros is exactly
\[
 -2\epsilon E_\mu[cg]+\sum_s w_s\log\left(
     1+\epsilon E_{P_s}[g(X)+g(Y)]+\epsilon^2E_{P_s}[g(X)g(Y)]\right).
\]
No derivative of a fitted optimizer, or exchange of a supremum with differentiation, is required. If the aggregate marginals of the trial already equal \(\mu\), the sum of the linear expectation terms is zero. The bound \(\log(1+x)\le x\) then bounds the change by
\(-2\epsilon E_\mu[cg]+\epsilon^2\sum_s w_sE_{P_s}[g(X)g(Y)]\). The pair upper can therefore improve to linear order on an active fixed test whose potential has a nonzero projection off the four prescribed functions, at only quadratic single-rate cost. An unbalanced trial retains its explicit linear correction in the display.

[증명] To apply this to a global cover one must use the displayed update for every selected entropy plane on its assigned overlap-macro rectangle. A direction improving one or several stationary tests can worsen others. A finite partition gives bounded directions, and the four orthogonality conditions become linear equations in the partition masses and conditional site moments. This provides a way to select deformation directions, leaving the complete signed-cover comparison as a separate step. [Full-marginal witness](../e758-middle/PROOF.md) · [Existing finite tests](../deeper-gate/polynomial/PROOF.md)

[수치만] Two quadrature orders, 8 and 12 per physical field bin, were also used on the same prospective shape change. At the .07 amplitude the signed fitted excess at overlap .69 is below −.0001561 at both quadrature orders, whereas at .97 it is above .0006432. The change improves one overlap range and leaves a positive large-overlap branch. These two orders use the same optimizer; they diagnose the trial shape and carry no global certificate. [Order 8](search8.log) · [Order 12](search12.log)
