# At which order do the two correlated replica saddles differ?

[물리] This calculation compares ordinary correlated RS for the hard count with the
positive-overlap optimized two-group one-step saddle. The replicated actions at
one block coincide after an exact change of variables described in the hard-spin
derivation. The limiting replica operation itself is an assumption.
The observable is the log count per spin at fixed depth. Here \(x\) denotes the
breakpoint, \(q\) the soft overlap, \(V\) the annealed site variance, \(v=V(e_c)\),
\(d=2-2e,\ D=V-d\), and \(\delta=e-e_c>0\).
[Hard-spin derivation](../bray/LANDAU.md) · [Two-group action and Legendre transformation](../dcl/DERIVATION.md)

[물리] Let \(Q\) be the outer Gaussian covariance in the two-group action, \(S\)
its bare interaction matrix and \(H\) the Hessian of the normalized site partition.
The terms quadratic and cubic in \(Q\) in the canonical pressure are
\[
 (1-x)\operatorname{tr}[(SQ)^2-(HQ)^2]/4+
 (1-x)(2-x)\operatorname{tr}[(HQ)^3]/6 .
\]
Introduce \(P=(1-x/2)Q\). The whole displayed expression at fixed \(P\) is now
its \(x=0\) value times \(f(x)=(1-x)/(1-x/2)^2=1-x^2/4+O(x^3)\).
This holds also in transverse directions and for varying scalar \(k,y\).
There is consequently no missing term from subsequently varying the stationary
\(P,k,y\) when computing the derivative in \(x\) to fourth order.

[물리] Write \(q_0\) for the soft amplitude on the stationary RS branch.
At the transition its soft direction is \(u=(1,1-k)\) in the \((w,T)\)
coordinates of the two-group derivation. Along it the centered
normalized site partition has Wick terms \(v q_0 H_2/2\) and
\(F_4 q_0^2 H_4/24\), in probabilists' Hermite convention.
The \(Q^4\) coefficient on this ray in \(x^{-1}\log\mathbb E Z^x\) is
\[
 b(x)=\frac{x-1}{48}F_4^2+
 \frac{(x-1)(x-2)}8 v^2F_4+
 \frac{5(x-1)(x-2)(x-3)-x(x-1)^2}{32}v^4 .
\]
Indeed \(\mathbb E H_4^2=24,\ \mathbb E H_2^2H_4=24,\
\mathbb E H_2^4=60\). The last term includes the subtraction arising from
taking the logarithm. Transforming to the fixed \(P\) coordinate gives
\(b'(0)+2b(0)=-(F_4-3v^2)^2/48\).
If \(H_c\) is the positive half-normal tilted to mean \(m_c=2e_c\), the
Wick generating function on the critical soft ray is
\(e^{-z^2/2}\mathbb E\cosh(z(1+H_c-m_c))\). Thus
\[
 F_4-3v^2=\kappa=\mathbb E(1+H_c-m_c)^4-3(1+v)^2.
\]
In the scalar canonical pressure or its fixed-depth Legendre functional the
two soft terms on shell at \(x=0\) equal \(-v^3q_0^3/6+O(q_0^4)\),
where \(q_0=D/v^2+O(\delta^2)\). For \(x=O(q_0)\), the part that changes is
\[
 \frac{v^3q_0^3}{24}x^2-\frac{\kappa^2q_0^4}{48}x+O(q_0^6).
\]
At this precision a shift of the other stationary variables contributes
only to the remainder. In particular at the stationary soft amplitude the
linear forcing in \(q_0\) from the displayed \(x\)-dependent terms is
\(O(q_0^4)\), its curvature is of order \(q_0\), and its reoptimization
changes the value by \(O(q_0^7)\). The transverse and scalar coordinates
have nonzero curvatures at criticality. Equivalently the envelope theorem
can be applied before the scalar Legendre step.

[물리] The stationary breakpoint and the resulting fixed-depth difference are
\[
 \frac{x}{q_0}\to\frac{\kappa^2}{4v^3}=0.62707212647033590330\ldots ,
 \qquad
 \Sigma_{\rm RS}-\Sigma_{\rm 1RSB}
 =\frac{\kappa^4}{384v^3}
  \left(\frac{D'(e_c)}{v^2}\right)^5\delta^5+O(\delta^6)
 =64.38691140045386316\ldots\,\delta^5+O(\delta^6).
\]
These are expansions of the regular physical saddles. No fifth-order
coefficient for the random discrete count follows. The finite covariance
test in the same folder solves both sets of equations at a common \(y\) and
compares canonical pressures. The two solutions have a common cubic defect.
Their difference is of order \(\delta^5\), so transforming it to a common
fixed depth leaves its leading coefficient unchanged: the conjugates differ
by \(O(\delta^4)\) while the annealed depth susceptibility is finite and
strictly positive.
