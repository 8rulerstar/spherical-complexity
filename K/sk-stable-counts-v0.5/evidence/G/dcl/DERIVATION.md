# The zero-temperature two-group saddle at the annealed instability

[물리] The sign convention is depth \(e=-f>0\). De Chirico and Leuzzi v2 study the
complexity of marginal TAP states obtained from colliding a minimum and an index-one
saddle. Their construction breaks BRST symmetry even on its annealed branch.
The one-step symmetry breaking below the instability is a separate symmetry, among
states. At zero temperature the spin readout in (F14) is \(\operatorname{sgn}h\).
The paper supplies no measure-preserving correspondence from its TAP saddle count
to all one-flip-stable vertices. Whenever its prediction is compared with the discrete
count we explicitly interpret its zero-temperature branch as a candidate for that
count. [Primary source, main text and Appendices C and F](https://arxiv.org/pdf/2609.04006v2)

## Canonical action

[물리] Write \(q=l_{Q1},k=k_A,l=k_{A1},c=w_{C1},x=m_1\), with \(y\) the canonical
depth parameter. Let \((w,T)\) be centered Gaussian with covariance
\[
 Q=\begin{pmatrix}q&yq+l\\yq+l&y^2q+2yl+c\end{pmatrix},
 \qquad S=\begin{pmatrix}-y&1\\1&0\end{pmatrix}.
\]
Put \(a=k+y,\ d_0=1-q,\ j=yq+l\). Completing the square in each sign half of (F9)
and summing (F20) and \(y\) times the depth (the negative of (F19)) gives
\[
 G=G_0(y,k)+(1-x)\operatorname{tr}((SQ)^2)/4+x^{-1}\log \mathbb E P^x,
 \qquad G_0=-k^2/2+y^2/4+\log[2\Phi(a)],
\]
\[
 P=\frac{e^{-Q_{22}/2}}{2\Phi(a)}
 \sum_{\epsilon=\pm1}e^{\epsilon T}
 \Phi((a-j+\epsilon w)/\sqrt{1-q}).
\]
The \(x=0\) limit is \(\mathbb E\log P\). Gaussian translation verifies both
\(\mathbb E P=1\) and the generating function for all Wick coefficients,
\[
 \mathbb E P(w+u,T+z)
 =\frac{\sum_{\epsilon=\pm1} e^{\epsilon z}\Phi(a+\epsilon u)}{2\Phi(a)} .
\]
Thus \(P-1\) starts in second Gaussian chaos, with Hessian
\(H=\left(\begin{smallmatrix}-aR&R\\R&1\end{smallmatrix}\right)\), \(R=\phi(a)/\Phi(a)\). On the annealed branch
\(k=R,\ e=y/2+k,\ V=1-2ek,\ d=2-2e,\ D=V-d\). These identities determine
\(e_c\) from \(D=0\) without extrapolating the overlap.

## Bifurcation and the cubic coefficient

[물리] Orthogonality of different Hermite orders and the second and third
moments of a centered Gaussian quadratic form give the expansion
\[
 G-G_0=\frac{1-x}{4}\operatorname{tr}((SQ)^2-(HQ)^2)
       +\frac{(1-x)(2-x)}6\operatorname{tr}((HQ)^3)+O(\|Q\|^4).
\]
This is the expansion of a finite-dimensional physical saddle. The remainder
is uniform for bounded \(y,k\) near their critical values and \(x\in[0,x_0]\),
\(x_0<1\). Derivatives of the two sign masses in the generating function
have Gaussian-polynomial envelopes on fixed neighborhoods of the origin.
One may split the standard-normal integration variables at
\(\|Q\|^{-1/8}\), expand the sign masses and their logarithm on the inner
set, and bound the outer set by Gaussian tails. Differentiation a fixed
number of times obeys the same argument. Orthogonality kills the order-three
Wick contractions of ranks 2 and 4.

[물리] At criticality \(\det(H-S)=D=0\), \(H-S=zz^\top\), \(z=(k-1,1)^\top\).
The zero mode is \(Q=q uu^\top\), \(u=(1,1-k)^\top\). In fact \(H+S\) is
invertible, and the linearized saddle gives
\(\operatorname{sym}((H+S)Qzz^\top)=0\), hence \(Qz=0\).
Off criticality use the same \(u\) with the moving annealed \(k\).
Then \(u^\top H u=V,\ u^\top S u=d\). The eliminated components of \(Q\)
are \(O(Dq+q^2)\) by the nonsingular transverse Hessian. Changing \(k\)
costs \(O(q^4)\) because \(G''_{0,kk}=V-2\ne0\). In a small neighborhood
of the branch the reduced action is
\[
 G-G_{\rm ann}=(1-x)\{-(V^2-d^2)q^2/4+(2-x)V^3q^3/6\}+O(q^4+D^2q^2).
\]
The nonzero stationary \(q\) is \(2D/[(2-x)v_c^2]+O(D^2)\).
Eliminating it leaves the leading depth gain proportional to
\(4(1-x)/(2-x)^2\). Its only breakpoint stationary point on \(0\le x<1\)
is \(x=0\). Its second derivative there is nonzero, so \(x=O(D)\).
The observed branch has \(x>0\) and \(Q\succeq0\). Extrapolation of
\(x/q\) is in the independent finite-overlap data. Stationarity in \(y\)
at fixed depth changes the value at order \(D^4\). This yields the
following formal asymptotics of the physical branch
\[
 \Sigma_{\rm ann}-\Sigma_{\rm 2G,1RSB}
 =\frac{D^3}{6v_c^3}+O(D^4)
 =14.40609703287438975601863536666\ldots(e-e_c)^3+O((e-e_c)^4).
\]
[물리] This coefficient agrees algebraically with the discrete manuscript
coefficient \(D'(e_c)^3/(6v_c^3)\). On the uncontinued annealed saddle
itself the difference is identically zero. The nonzero expression uses the
stationary broken branch.

## Fourth order as a check on the saddle and the Legendre transform

[물리] Write \(B=(u,(0,1)^\top)\), \(Q=B\left(\begin{smallmatrix}q&j_1\\j_1&t_1\end{smallmatrix}\right)B^\top\).
In this basis \(B^\top HB=\left(\begin{smallmatrix}V&1\\1&1\end{smallmatrix}\right)\),
\(B^\top SB=\left(\begin{smallmatrix}d&1\\1&0\end{smallmatrix}\right)\). The transverse quadratic term at \(x=0\) is
\[
 -\{D[(V+d)q^2+4qj_1+j_1^2]+(V+d)j_1^2+4j_1t_1+t_1^2\}/4 .
\]
The linear terms in \((j_1,t_1)\) from cubic chaos are
\(q^2(2V^2j_1+Vt_1)\). Using \(D=v_c^2 q+O(q^2)\) gives
\(j_1=v_cq^2+O(q^3),t_1=O(q^3)\). Transverse optimization adds
\(v_c^3 q^4/2\). At the leading stationary \(q\), the coefficient linear in
\(x\) at order \(q^3\) cancels, so \(x=O(q)\) influences order five and above.

[물리] Use \(v=v_c,r=1-k,a=y+k\), all at criticality. Along the soft ray the
second and fourth chaoses are \(vq H_2/2\) and \(F_4 q^2 H_4/24\), with
\[
 F_4=r^4+4r^3 k-6r^2 a k+4r(a^2-1)k+(3a-a^3)k .
\]
In \(\mathbb E\log P\) the fourth-order coefficient is
\(B_4=-F_4^2/48+v^2F_4/4-15v^4/16\). These are respectively
the \(H_4^2,H_2^2 H_4,H_2^4\) contractions. Allowing \(k\) to move
adds \(-(v F_k/2)^2/[2(v-2)]\), \(F_k=-k+(2r-a)(v-1)\). Set
\(A_4=B_4+v^3/2-(v F_k/2)^2/[2(v-2)]\).
On evaluation at the annealed conjugate \(y(e)\) the canonical deficit is
\[
 (V^2-d^2)^3/(48V^6)-A_4(D/v^2)^4+O((e-e_c)^5).
\]
Stationarity in the depth conjugate adds the squared derivative of the canonical
deficit divided by \(2G_{\rm ann}''(y_c)\). Since
\(G_{\rm ann}''(y_c)=v/[2(2-v)]\), the fixed-depth coefficient is
\[
 [\delta^4]\frac{(V^2-d^2)^3}{48V^6}
 - A_4\left(\frac{D'}{v^2}\right)^4
 +\frac{D'^6}{8v^6}\frac{v}{2(2-v)}
 =25.344962822883926830066694182605\ldots .
\]
[수치만] The sum of the preceding canonical and conjugate pieces is
\(-202.43615777145410613+227.78112059433803296\). The algebraic coefficient
and a direct 130-digit integration of the five equations (F14) to (F18) are
separate implementations. The nine nonzero overlaps range from \(3\,10^{-3}\)
to \(1.28\,10^{-8}\). Extrapolating the last two gives \(14.4060970328743750\)
and \(25.3449628228839651\). The effective fifth-order remainder at the last
two points is \(817.78253329\) and \(817.78254944\), respectively.

## Published checkpoints and fixed-depth reproduction

[물리] Appendix C, (C21) and (C22), gives \(e+\sqrt{y^2/4-k^2}=1\)
at zero temperature. Since \(e=y/2+k\), squaring is equivalent to \(V=d\);
\(1-e>0\) and \(y>2k\) hold at the computed point.
The paper prints \(y_*=0.8320668,\ e_*=0.6721330\) with its energy sign reversed.
Table I's zero-temperature values in depth convention are 0.79067 (annealed),
0.76520 (full two-group 1RSB), and 0.76317 (Parisi comparator). Table II distinguishes
full and reduced saddles; the full zero is reported at 0.765203540763.
[Appendix C and Tables I and II](https://arxiv.org/pdf/2609.04006v2)

[수치만] The fixed-depth implementation uses a different set of stationarity
identities from the five half-line averages in the critical-point implementation.
Writing \(\nabla=(\partial_w,\partial_T)\), differentiation at fixed \(Q\)
and Gaussian integration by parts give
\[
 SQS=\langle\nabla\log P(\nabla\log P)^\top\rangle_x,\qquad
 e=y/2+k-(1-x)(QSQ)_{11}/2.
\]
Indeed \(\partial_Q P=-\nabla^2P/2\) as a symmetric tensor differential,
by the Gaussian shift generating function. For the same calculation the \(k\)
equation is \(k=\langle\partial_a\log(P\Phi(a))\rangle_x\). We use these four
equations, the breakpoint derivative of \(G\), and the depth equation.
The old five-equation continuation in C only supplies initial guesses.
Independently resolving both quadrature orders gives the following values.

| Depth | Two-group 1RSB complexity |
|---:|---:|
| 0.675 | 0.122972580406634 |
| 0.680 | 0.118696067757708 |
| 0.690 | 0.109775887916754 |
| 0.700 | 0.100284417820833 |
| 0.720 | 0.079049655039125 |
| 0.750 | 0.037048052730959 |
| 0.7578 | 0.021437687461690 |
| 0.764 | 0.004460655968399 |

[수치만] The full 47-point table includes all solver parameters and changes under
quadrature refinement. At the published Table II root the calculated complexity
is \(2.52\,10^{-10}\), consistent with the earlier direct-equation check.
The physical branch is selected by continuation. Numerical stationarity
does not prove that every stationary point belongs to it.

## Reproduction

Run the following commands from this directory with NumPy, SciPy and mpmath installed.

~~~sh
python -B landau.py
python -B precision_saddle.py
python -B finite_curve.py
~~~
