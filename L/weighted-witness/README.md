# A positive fixed-spectrum two-direction functional

**[Interval certificate]** Take \(p=24,\ u=1/100,\ s=u/(1+u),\ r=1-s\). For \(d=2-x\), define
\[
 D=d(s^2+rd),\qquad
 N=s^4[795-1141d/s+47398d^2/s],\qquad
 k=2N/(D+\sqrt{D^2+4N^2}).
\]
This bounded trial has \(|k|<1\) away from the upper edge. Let \(\rho\) be semicircle measure, \(f=s/D\), and \((q,\ell_1,\ell_2)=\int(1,d,d^2)fk\,d\rho\). The fixed-spectrum jet gain plus half the angular log determinant lies in
\[
 [\,6.0154440610260,\ 6.0154465528610\,]\,10^{-6}.
\]
Over the whole closed interval \(1/100-10^{-12}\le u\le1/100+10^{-12}\) the same trial, with \(s,r\) evaluated at that \(u\), gives \([6.0106724123370,6.0202182014685]\,10^{-6}\). Interval arithmetic encloses the varying parameters jointly on every integration panel. [Parameter interval certificate](certified-band.txt)

This concerns the limiting jet-and-shell functional evaluated at this trial. The [marked pair argument](ARGUMENT.md) gives the separate lower comparison for the specified Hessian and global derivative gates.

**[Proof of the numerical enclosure.]** The endpoint logarithm is integrated without an evaluation at its singularity. The identity \(1-k^2=2D/(D+\sqrt{D^2+4N^2})\) leaves the angular cost
\[
 \tfrac12\{\log2+\tfrac12+r^2/2-
 \int\log(D+\sqrt{D^2+4N^2})\,d\rho\}.
\]
Indeed, for \(x=2\cos\theta\) the semicircle density is \(2\sin^2\theta/\pi\). The cosine expansion of \(\log|1-r e^{i\theta}|^2\) has semicircle expectation \(r^2/2\). Its radial limit at \(r=1\) is integrable and gives \(\int\log(2-x)d\rho=1/2\). The identity \(s^2+rd=1+r^2-rx\) proves the claimed constant.

Split the half-angle variable at one, use \(t=\tan(\theta/2)\) on the near branch, and its reciprocal on the other. Both domains become \([0,1]\), and both weights for \(\rho\) become \(16t^2/[\pi(1+t^2)^3]\). For the two branches \(d\) is respectively \(4t^2/(1+t^2)\), \(4/(1+t^2)\); the \(f\rho\) weights are \(4s/[\pi(1+t^2)^2(s^2+rd)]\) times \(1,t^2\). All transformed integrands extend smoothly to zero.

The quadrature computes interval Taylor coefficients through order four on each entire real integration panel. A Simpson sum on a panel of width \(h\) differs from its integral by at most \(h^5\sup |f^{(4)}/4!|/120\). All derivative, quadrature and subsequent covariance operations use the directed arithmetic described in [the interval implementation](../sk/directed.hpp). A rational Machin-series check verifies the \(\pi\) bounds. The jet part uses the inverse of the symmetric two-dimensional value/planar-gradient covariance and a positive-determinant test. At \(\ell=sq-\ell_1\), \(Q=1-q^2\), its target is \((z,-\ell/\sqrt Q)\), with \(z=(2-s)u[1+2(p-1)u/p]/(2+pu)\). The remaining transverse term uses \(s-\ell^2/Q\) and \(\ell_2-2s\ell_1+s^2q+q\ell^2/Q\). [Interval arithmetic and exact tested formula](witness.cpp)

The predicate accepts a lower bound of \(5\cdot10^{-6}\) and rejects \(7\cdot10^{-6}\) using the same computed interval. The latter exceeds its upper endpoint. The interval run used 4,838 Simpson leaves. An independent angular Gauss calculation integrates \(\log(1-k^2)\) directly and solves the planar covariance system. **[Numerical only]** Both integration orders give \(6.0154453346\ldots\,10^{-6}\). [Directed output](certified.txt) · [Independent output](numerical.txt)

Run from this directory. The logarithm table is the one supplied under L/sk.

~~~sh
python3 -B check_pi.py
clang++ -std=c++20 -O3 -fno-fast-math -ffp-contract=off witness.cpp -o witness
./witness
./witness --band
python3 -B independent.py
~~~
