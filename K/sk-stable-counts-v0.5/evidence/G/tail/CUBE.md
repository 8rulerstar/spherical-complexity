# Independent check of the discrete inequality at depth .763

[증명] This check uses the ordinary finite-temperature pressure of the whole Ising
cube. Write \(p_n(\beta)=n^{-1}\log\sum_\sigma\exp(\beta n e_\sigma)\).
Every spin in \([e-\varepsilon,e+\varepsilon]\) contributes at least
\(\exp(\beta n(e-\varepsilon))\). Consequently its local upper complexity
with \(\log(1+X)\) is bounded by \(\max(0,\limsup p_n(\beta)-\beta e)\).
This applies also after imposing one-flip stability. Guerra's Theorem 3
bounds the pressure by any nondecreasing trial, under the normalization
\(\xi(q)=q^2/2\). Gaussian concentration transfers the expected bound to the
typical pressure. [Guerra, Theorem 3 and Eq. (14)](https://arxiv.org/pdf/cond-mat/0205123#page=7)

[증명] The trial uses \(\beta=14\) and the ten explicit intervals in
cube_trial.py. On a step \([a,b]\) of height \(\gamma=\beta x>0\) in energy
units, the recursion is \(u\mapsto\gamma^{-1}\log\mathbb E e^{\gamma
u(z+\sqrt{b-a}\,G)}\). Its terminal data is \(\beta^{-1}\log(2\cosh\beta z)\);
the trial pressure divided by \(\beta\) subtracts \(\sum\gamma(b^2-a^2)/4\)
from the value at zero. On the last step \(\gamma=\beta\) and the exact
convolution adds \(\beta(b-a)/2\). The \(\log 2\) normalization is already in
the terminal data.

[증명] Every intermediate exact \(u\) is even, convex and 1-Lipschitz by
Hölder's inequality and monotonicity. Thus \(e^{\gamma u}\) lies below
the chord between consecutive grid points. If \(p\) is the Gaussian mass in
a noise cell \([jh,(j+1)h]\) and \(f\) its fractional first moment, the
integrated chord weights are \(p-f,f\). Gaussian integration gives
\(f=\sqrt{b-a}\,[\phi(jh/\sqrt{b-a})-\phi((j+1)h/\sqrt{b-a})]/h-jp\).
The code rounds weights and node values upwards to integers at scale \(10^{30}\);
the positive convolution is exact integer arithmetic. Outside the grid use the
Lipschitz extension from its final node. Outside noise radius \(Kh\) the
missing integral divided by \(e^{\gamma u(z)}\) is at most
\(2e^{\gamma^2(b-a)/2}\Phi((\gamma(b-a)-Kh)/\sqrt{b-a})\).
Arb encloses the Gaussian functions, the logarithm, the correction and
the subtraction of the target depth. Choosing \(K\) by a float estimate
does not affect the argument because its actual value is used in the tail.

[구간산술 인증] For \(e=.763\), mesh \(1/440\) gives the whole-cube upper
\(0.003767907\). Mesh \(1/220\) also implies a strict violation by both
physical predictions. The same estimators reject a target of \(0.003\).
This independently verifies the discrepancy even without the more precise
stable-state upper \(0.003560241862917809\) imported from E. A failed cap
on this estimator has no lower-bound interpretation for the spin count.
[Directed calculation](cube_trial.py) · [Output](cube.log)
