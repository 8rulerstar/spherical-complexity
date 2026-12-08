# A moment-constrained lower bound at depth .75

[증명] [구간산술 인증] In Gaussian SK with zero diagonal and no margin, let \(Y_n(I)\) count one-flip stable states with depth in \(I\). For every open neighborhood \(I\) of .75 and every \(s<.01029223657\),
\[
 \mathbb P\{Y_n(I)\ge e^{ns}\}\longrightarrow1 .
\]
The same statement holds with the rigorous \(J\) below replacing .01029223657. This lower improves the earlier .00325396228746 at the same point. Translations of these laws give positive lower bounds up to .7528. [Translated bounds](TRANSLATIONS.md) The improved subfamily prescribes a positive margin and a quartic field moment as well as the field mean and variance. The energy-local exponent for the full stable count is not determined by this bound. [Earlier bounds](../lower/PROOF.md) · [Directed certificate](altered-primary.log) · [Second cover](altered-replay.log)

## Field law and pair test

[증명] Set \(e=.75,b=.001,d=2.3,h=1.82\) and \(\psi(x)=((x-b-d)^2-h)^2\). Against \(N(e,1)\) use a row density proportional to
\[
 {\bf1}_{x\ge b}\exp(l_0 x+g_0x^2-k_0\psi(x)),\qquad
 g_0=-.3549,\quad k_0=.025 .
\]
Write \(p\) for its normalizing integral and choose \(l_0\) for mean \(m=1.5\). The mean increases strictly with \(l_0\) since its derivative is the variance. With \(M=E X^2,\ v=M-m^2,\ Y=E\psi(X)\), the one-state log count rate for thin windows at these three expectations is
\[
 J=\log2-e^2/2+\log p-l_0 m-g_0 M+k_0Y .
\]
For this identity, condition on the common Gaussian shift of one state's fields, use the displayed product weight, and undo it on the windows. The shift objective has its stationary point at \(e\) because \(E X=2e\), and has curvature at most \(-1\) by log-concavity. The independent tilted rows retain a fraction tending to one in each fixed moment window at the saddle. Conditioning the shift to a \(1/\sqrt n\) interval there retains a positive fraction of the single weighted mean. [One-state transfer](../../lower/continuation.md)

[구간산술 인증] A monotonicity bracket puts \(l_0\) within \(3\cdot10^{-13}\) of 1.73167660581226. Directed univariate integration gives \(v\) within \(4\cdot10^{-12}\) of .49600023134, and \(J\) within \(8\cdot10^{-12}\) of .01029223658. The direct half-line floating-point quadrature gives .010292236578744 for \(J\). [Directed moment integrals](single4.py) · [Half-line implementation](independent_one.py) · [Half-line output](independent-one.log)

[증명] At fixed overlap \(q\), each block has signed correlation \(r=\pm q\) and weight \(w=(1+r)/2\). Let \(I_r(z)\) be the expectation of the product of two trial weights \({\bf1}_{x\ge b}\exp(lx+gx^2-k\psi(x))\) under a bivariate unit-variance Gaussian of means \(z,z\) and correlation \(r\), and \(\mu_r\) the mean of either coordinate under that normalized law. Check \(k\ge0,\ 2g+4kh\le0\) for the trials. The log of the weight is then concave on its half-line, so that \(-z^2/2+w\log I_r(z)\) is strongly concave with modulus one. Its derivative equals \(\mu_r-2z\). The supremum is consequently bounded by the trial value plus \((\mu_r-2z)^2/2\). The pair exponent minus twice the one-body exponent is bounded in the thin-window limit by
\[
 B(q)=\log2+H((1+q)/2)-2lm-2gM+2kY-2J+
 \sum_{r=\pm q}\{-z_r^2/2+w\log I_r(z_r)+(\mu_r-2z_r)^2/2\}.
\]
The shared-sum bridge contributes a bounded factor on each compact overlap range. Its proof applies since \(W(U+C)W(U-C)\) is even in \(C\) and jointly log-concave in \(U,C\), and the two-site tilted cross-coordinate variance stays positive on compacts. [Bridge proof](../krylov-concentration/PROOF.md) · [Quartic gate and concentration](../../refinements/PROOF.md)

[구간산술 인증] At \(|q|\le.02\), use \(z_r=e+ar,\ a=ev/(2-v)\), and the canonical \(l_0,g_0,k_0\) exactly. Then \(B(0)=B'(0)=0\) by one-site stationarity, normalization and block exchange. Direct integration of the second derivative yields \(B''<0\) on every central panel. At zero it agrees with the separately derived \(v[(2e)^2-(2-v)^2]/(2-v)\). On \(.02\le|q|\le.998\), each panel freezes its two shifts and all its moment multipliers. Midpoint value plus the interval derivative times the displacement bounds \(B\) throughout. The varying quartic trial is needed up to \(|q|=.956\) in the primary run. Quadratic trials suffice on the other accepted panels. For \(|q|\ge.998\), \(H(.001)<J\) gives a strict gap by Hamming counting using the one-state upper on the moment window. There are 791 panels in the main overlap cover, including 256 central and 512 direct quartic panels. A separate mesh covers the same range with 798 panels. The same evaluator at \(q=.821\) returns approximately \(-.000314521\) on the proposed shifts and \(+.004821301\) when the disagreement-block shift is increased by .15. [Primary overlap cover](altered-primary.csv) · [Alternate cover](altered-replay.csv)

[증명] On the central panels the canonical pair and the single-state weight use the very same site multipliers. There is no error from undoing the moment windows in the central second-moment comparison. The \(O(n^{-1/2})\) overlap prefactor times \(\exp(-cnq^2)\) is summable on the overlap mesh. The finite union of remaining compact panels has a strict gap, preserved for sufficiently thin fixed moment windows by continuity of the weight-undo factors. The Hamming tail also has strict slack. Thus the gated canonical count has bounded second-moment ratio and Paley-Zygmund gives the raw exponent \(J-o_\eta(1)\) with positive probability. Drop the moment windows, retaining the strictly positive margin and a narrow energy window inside \(I\). The same energy and margin order-statistic concentration as in the SK draft gives the count bound with probability tending to one. The diagonal correction, if one works initially in full GOE, is negligible uniformly over all spins. No concentration of unbounded quartic empirical moments across disorder is needed for this unrestricted lower bound. [Amplification](../../lower/continuation.md)

## Enclosing the Gaussian integrals

[증명] Write \(\rho=|r|\), \(s=x+y-2z,\ t=x-y\). The integrand before polynomial factors is
\[
 f(x,y)=\frac{\exp[-s^2/(4(1+r))-t^2/(4(1-r))
             +l(x+y)+g(x^2+y^2)-k(\psi(x)+\psi(y))]}
                  {2\pi\sqrt{1-r^2}} .
\]
For a frozen shift its logarithmic derivative is \(S=r/(1-r^2)+s^2/[4(1+r)^2]-t^2/[4(1-r)^2]\). Integrating \(f,xf,Sf,xSf\) supplies \(\log I\), the mean, and their derivatives. In the central trial with \(z=e+ar\) add \(as/(1+r)\) to \(S\); differentiating under the integral gives the second-derivative factor \(S^2+S'\). Ratios for the mean are differentiated by the quotient rule.

[증명] On \([b,9]^2\) divide each coordinate into \(j\) equal bins of length \(s_0\) and use \(N\)-point Gauss-Legendre on each. If \(M_f\) bounds the complex integrand with one variable within distance \(R\) of the integration interval, the other real, then the two-dimensional error is at most
\[
 2(9-b)^2 M_f\,
 \frac{(s_0/R)^{2N}}{(2N+1)\binom{2N}{N}^2}.
\]
For one bin the Hermite interpolation polynomial matching values and derivatives at the Gauss nodes gives the pointwise remainder bounded by \(\sup|f^{(2N)}|\prod_i(x-x_i)^2/(2N)!\). The integral of this monic scaled Legendre polynomial squared is \(s_0^{2N+1}/[(2N+1)\binom{2N}N^2]\) by its leading coefficient and orthogonality norm. Gauss weights are positive and integrate that interpolation polynomial exactly. Cauchy's derivative bound contributes \(M_f(2N)!/R^{2N}\). Apply the one-dimensional bound in each coordinate by telescoping the product of integral and quadrature operators.

[증명] With \(R=1.5\), a valid modulus for the basic density is
\[
 M_0=\exp\!\left(\frac{l^2}{-2g}-gR^2+4kR^2(h+2R^2)+
                    \frac{R^2}{2(1-\rho^2)}\right)/(2\pi\sqrt{1-\rho^2}).
\]
Indeed \(\operatorname{Re}((t+is)^2-h)^2\ge-4s^2(h+2s^2)\) for real \(t,s\); real Gaussian square terms may be dropped. Bounding the modulus of each polynomial score on this disk gives the factors in the enclosure code. In the central \(|r|<.1,\ |a|<.5,\ |z|<1.2\) panels a multiplier \((1+9+R)10^6\) covers all differentiated polynomials through \(x(S^2+S')\). Direct substitution bounds \(|S|\) by 400 and \(|S'|\) by 1000 on these complex disks.

[증명] For the real tail with \(x\ge9,\ y\ge b\), put
\(P(x)=lx+gx^2-k\psi(x)-(x-|z|)^2/[2(1+\rho)]\).
The original density is bounded by \(e^{P(x)+gy^2/2+l^2/(-2g)}/(2\pi\sqrt{1-\rho^2})\). On \(x\ge9\) the verifier checks \(P'(9)<-1\) and \(P'\) decreases. Thus \(P(x)\le P(9)-(x-9)\). The side tails are added twice. For the value and ordinary derivative tests, the score factor is bounded by \(C(1+x)^3(1+y)^3\), with the explicit \(C\) in the code. Integration gives \(\int_0^\infty(10+t)^3e^{-t}dt=1366\) and the elementary half-Gaussian moment formula for \(y\). For the central second derivatives \(400(1+x)^5(1+y)^5\) suffices; each unnormalized half-line polynomial integral after extracting \(e^{P(9)}\) is at most \(10^6\) since \(g<-.1\). The one-dimensional normalization check uses the same argument at 12 with polynomial moments through four.

[증명] In the array implementation, basic binary64 additions, products, divisions, squaring and summation are enlarged outwards. Each basic bound is padded by \(2\cdot10^{-15}(1+|\mathrm{bound}|)\), including zero and subnormals; summing \(m\) bounded terms adds \(2\cdot10^{-15}m\sum_i\max(|l_i|,|u_i|)+10^{-15}\). Gaussian factors use a separately bounded exponential. For \(-48\le x<16\), evaluate the degree-15 Taylor polynomial of \(\exp(x/256)\) by Horner, then square eight times. On \(|x/256|\le.1875\) Taylor's remainder is at most \(e^{.1875}(.1875)^{16}/16!\); rounding of the coefficients and Horner operations gives additive error at most \(\gamma_{33}e^{.1875}\), \(\gamma_{33}=33\cdot2^{-53}/(1-33\cdot2^{-53})\). Relative error after squaring is below \(2\cdot10^{-11}\). Below \(-48\) monotonicity supplies the interval from zero to the computed upper at \(-48\). Arb encloses the Gaussian nodes, weights, analytic error and final logarithms. The primary rule uses \((N,j)=(28,4)\), the second mesh uses \((22,6)\). A separate pure-Arb tensor evaluator uses the unrotated precision matrix and Taylor coefficients of its exponent, thus checking the value and derivative algebra and the binary64 enclosure independently on the altered-law panels. [Array evaluator](enclosure.py) · [Central and exterior tests](strong.py) · [Pure-Arb evaluator](arb_replay.py)

## Further checks and reproduction

[구간산술 인증] The same whole-overlap method with Gaussian-truncated one-state targets yields \(J=.00503346647232485\) at \(b=.075\) and \(J=.00672065494435482\) at \(b=.06\), both with \(v=.49999\). Those families use a quartic dual only in the correlated part of the pair test. [Original Gaussian target checks](verify.py) · [Main .06 output](primary-0.06.log) · [Alternate .06 output](replay-0.06.log)

~~~sh
python -B propose.py
python -B verify.py 0.075 primary
python -B verify.py 0.06 primary
python -B verify.py 0.06 replay
python -B altered.py
python -B strong.py
python -B strong.py --replay
python -B independent_one.py
python -B arb_replay.py
python -B crosscheck.py
~~~
