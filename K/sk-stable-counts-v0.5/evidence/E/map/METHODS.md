# Energy boundary for the hard field-variance gate

[증명] Fix the hollow Gaussian SK convention and stability at zero margin. At energy depth \(e\), set \(m=2e,\ v=2-2e,\ M=m^2+v\). Each replica has its own local depth window and its own empirical variance cap. Let \(J(e)\) and \(R(e,q)\) denote the one-state and ordered-pair annealed exponents, the latter at overlap \(q\), after shrinking both energy windows to \(e\). Set \(\Delta(e,q)=R(e,q)-2J(e)\). Global spin reversal gives evenness in \(q\). [Finite Gaussian bridge and hard duality](../pair/METHODS.md)

[구간산술 인증] On \(e_c\le e\le.75,\ e_c\simeq.672132975880878\), the following boundary and contact are certified:
\[
.74564467728126<e_B<.74564467728129,\qquad
.747551290263<q_B<.747551290269 .
\]
For \(e<e_B\), zero is the unique global maximizer. At \(e_B\) exactly \(0,\pm q_B\) attain \(2J(e_B)\). For \(e_B<e\le.75\) some nonzero overlap has positive excess. Thus \(e_B\) is the infimum of the energies with strict positive excess. Below it, the supremum on the punctured overlap domain is zero and is unattained, by continuity at zero. [Central proof](center/PROOF.md) · [Middle cover](middle.log) · [Contact and continuation](contact.log) · [Independent evaluator](alternate.log)

[증명] For each fixed \(e_c\le e<e_B\) the capped family has local typical exponent \(J(e)\), giving the same lower bound for the unrestricted stable count. Explicitly, for any \(\alpha<J(e)\) and arbitrarily small fixed target width the probability of at least \(\exp(n\alpha)\) configurations tends to one. Widths are subsequently sent to zero. At \(e=e_B\) the unrestricted lower bound follows by taking subcritical centers sufficiently close inside each target window. A second-moment estimate at the exact finite-overlap tie is not asserted.

## The one-state and pair variational problems

[증명] Write \(r=\phi(t)/\Phi(t),\,u=t+r,\,W=1-ru\). Solve \(W/u^2=v/m^2\), set \(\beta=u/m,\ l_s=t\beta-e,\ g_s=(1-\beta^2)/2\). The moment-matched truncated Gaussian gives
\[
 J=\log(2\Phi(t)/\beta)+(1-tr-v)/2-e^2 .
\]
To check uniqueness and interpolation, normalize the prescribed mean to one. The corresponding quadratic multiplier \((1-u^2)/2\) decreases strictly in \(t\), as \(u'=W>0\). At fixed mean the derivative of the raw second moment with respect to this multiplier equals \(\operatorname{Var}(h^2)-\operatorname{Cov}(h,h^2)^2/\operatorname{Var}(h)>0\) since the tilted law has positive density on an interval. Therefore \(W/u^2\) decreases strictly in \(t\). The target \(v/m^2\) decreases with \(e\) throughout the calculation. The root thus increases with \(e\), including the continuation through .75. On the physical branch \(g_s\le0\). The cover starts at .6721329758, slightly below \(e_c\), using the smooth algebraic extension only for numerical endpoint bounds. [Moment projection](../field/PROOF.md)

[증명] For \(\rho=\pm q,\ w_\rho=(1+\rho)/2\), let \(K(z,\rho,l,g)\) be the logarithm of the expectation of the positive-quadrant indicator times \(\exp(l(X+Y)+g(X^2+Y^2))\) for Gaussian coordinates with means \(z,z\), unit variances and correlation \(\rho\). Put \(G_\rho(z)=-z^2/2+w_\rho K\). The marginal tilted moments are \(a_\rho=EX,\ c_\rho=EX^2\). With binary entropy \(H\), the hard exponent is
\[
 R=\inf_{l\in\mathbb R,\ g\le0}\left\{\log2+H(w_+)+
 \sum_\rho\sup_z G_\rho(z)-2lm-2gM\right\}.
\]
The tilted block laws are exchange-symmetric, so both replicas individually attain the required moments. At \(g=0\) the second-moment stationarity condition becomes the inequality \(\sum w_\rho c_\rho\le M\). The functions satisfy \(G_\rho''\le-1,\ G_\rho'=a_\rho-2z\), hence \(T_\rho=G_\rho+(a_\rho-2z)^2/2\) bounds the shift supremum for any trial \(z\). Every upper trial used on the full rectangle has \(g\le0\). At interior saddles the gradient in \(x=(z_+,z_-,l,g)\) is
\[
 (a_+-2z_+,a_--2z_-,2\sum w_\rho a_\rho-2m,2\sum w_\rho c_\rho-2M).
\]
An interior root gives the true hard exponent. The two shift maxima are unique. For fixed shifts the tilt Hessian is positive definite, as the two statistics are linearly independent up to constants on an open quadrant. Taking the shift supremum preserves strict convexity here by testing the shifts attaining the supremum at an interior convex combination. [Exact hard pair formula](../pair/METHODS.md)

## Global cover and finite-overlap contact

[구간산술 인증] For \(0<|q|\le.1\), \(\Delta/q^4<-.0000165\). The same central verifier proves \(J''<-13.38\) on the relevant closed energy interval. With \(x\) fixed on a middle rectangle the upper obtained from \(T_++T_-\) separates into a function of \(q\) and
\[
 f(e)=-4le-2g(4e^2+2-2e)-2J(e).
\]
Here \(f''=-16g-2J''>0\), so it suffices to check both energy endpoints. Evaluate the upper at the central overlap and add its interval derivative times the full midpoint displacement. There are 6,993 accepted rectangles on \(.1\le |q|\le.998\) from .6721329758 through .74564467 and through .74564469 outside [.745,.750]. Exact rational sweeps at the energy endpoints verify that the active rectangles tile the required intervals on all 65 successive energy slabs. For \(|q|\ge.998\) counting partners in a Hamming ball gives \(R\le J+H(.001)\). Concavity of \(J\) and the two endpoint checks prove \(J/2>H(.001)\) over this full interval. [Central bound](center/PROOF.md) · [Middle boxes](middle-boxes.csv) · [Sweep and Hamming controls](alternate.log)

[증명] On the missing transition rectangle define the smooth saddle objective \(F=\log2+H(w_+)+G_+(z_+)+G_-(z_-)-2lm-2gM\). To enclose the root of \(F_x=0\), choose a representable approximate inverse \(C\) of \(F_{xx}\), a fixed refined center \(x_0\), outward radii \(r_i\), and \(q,e\) half-widths \(h,k\). On the full box check, for each \(i\),
\[
 |(CF_x)_i(x_0,e_0,q_0)|+
 |(CF_{xq})_i|h+|(CF_{xe})_i|k+\sum_j |(I-CF_{xx})_{ij}|r_j<r_i.
\]
The map \(x\mapsto x-CF_x(x,e,q)\) takes the box into itself and contracts in the weighted maximum norm. The bound on \(I-CF_{xx}\) also implies invertibility of \(C,F_{xx}\). The enclosed saddle has \(g<0\). The implicit function and envelope identities give
\[
 \Delta_{qq}=F_{qq}-F_{qx}F_{xx}^{-1}F_{xq},\qquad
 \Delta_e=4(l_s-l)+2(8e-2)(g_s-g).
\]

[구간산술 인증] On [.74564467,.74564469] times [.745,.750], 1,024 boxes give \(\Delta_{qq}<-.09520,\ \Delta_e>.70760\). The derivative points inwards at both ends of the overlap interval. There is thus a unique interior positive maximizer in this strip, and its value increases strictly with energy. At \(q_0=.747551290266,\ e=.74564467728126\), strong concavity bounds the maximum above by \(\Delta(e,q_0)+\Delta_q(e,q_0)^2/.18<0\). At \(e=.74564467728129\) the lower bound on \(\Delta(e,q_0)\) is positive. Across this narrow energy bracket the two quoted \(q_B\) endpoints have opposite \(q\)-derivative signs. For \(e\in[.74564469,.75]\), another 32 boxes at fixed \(q_0\) give \(\Delta_e>.68395\), with strictly positive starting value. This proves the boundary and its tie set in conjunction with the complementary regions. [Local boxes](contact-boxes.csv) · [Enclosures](contact.log)

[구간산술 인증] The independent evaluator uses \(I=(X+Y)/2,\ C=(X-Y)/2\) and the cancellation-free block log normalizer
\[
 -\tfrac12\log(A_1A_2)
 +(2gz^2+2lz+(1+\rho)l^2)/A_1+\log p,\qquad
 A_{1,2}=1-2g(1\pm\rho).
\]
It evaluates \(p=\Phi_2(t,t;r)\) by integrating \(\exp[-t^2/(1+\sin\theta)]/(2\pi)\) from 0 to \(\arcsin r\) and adding \(\Phi(t)^2\). The primary route uses Owen's integral. The second implementation also calculates \(J\) from its direct log normalizer and an independent 84-step scalar root enclosure. It rechecks the middle partition, every local Hessian box, the positive continuation, the two energy signs and both inward \(q_B\) slope signs. The two evaluators share Arb and the implicit differentiation identities. The center has its own second calculation. [Independent implementation](alternate.py) · [Center reproduction](center/recheck.py)

[구간산술 인증] Extending middle negativity to \(e=.74564469,q=.747551290266\) fails. The same rectangle test gives a positive upper and direct evaluation at the hard saddle gives an actual excess greater than \(9.12\,10^{-9}\). Likewise the strengthened claim \(\Delta_{qq}\le-.14\) fails at \(e=.74564467728,q=.747551290266\), where the enclosing ball is centered near \(-.1297567369092\). [Numerical controls](alternate.log)

## From the overlap inequalities to a lower exponent

[증명] Fix a subcritical energy. By continuity and compactness, finitely many strictly negative upper trials suffice on [.1,.998]. In the contact strip the moment-matched saddles themselves give such trials at each point. Any trial with zero quadratic multiplier can be perturbed slightly to the negative side. In the central region the trial matches the shift slopes. After subtracting its quadratic Taylor term and dividing by \(q^4\), the residual extends continuously to zero and remains strictly negative under small parameter changes. At \(v'=2-2e-\epsilon\) the quadratic curvature is \(v'(2-v'+2e)(2e+v'-2)/(2-v')<0\); use updated central shift slopes \(\pm ev'/(2-v')\). Now choose sufficiently small positive margin \(b\). Gaussian integration on a translated quadrant preserves these strict bounds, including the sign of the calibrated quadratic multiplier. At \(e_c\), taking the tighter variance strictly before choosing \(b\) gives a negative multiplier. The Hamming tail has a strict gap as well.

[증명] At these stricter parameters weight the count by the calibrated one-state linear and quadratic multipliers and impose a two-sided narrow gate on both empirical moments. The overlap-dependent central trials change the multipliers by \(O(q^2)\), so the window error is \(O(\eta q^2)\). Choose \(\eta\) after \(\epsilon,b\) to preserve the strictly negative quadratic gap. The conditional Gaussian bridge and shift saddle give an \(O(n^{-1/2})\) prefactor per interior overlap. Summing over the Gaussian overlap mesh costs a bounded factor. Paley–Zygmund gives positive constant probability. The order statistic of the margin, energy, and norm slacks has variance \(O(1/\log n)\), yielding the count with high probability in the target windows. Let \(\epsilon,b\downarrow0\) and apply the matching one-state Markov upper bound. Positive pair excess at supercritical energy leaves the corresponding quenched exponent undetermined. [Weighted gates and amplification](../lower/exact/METHODS.md) · [Order statistic](../lower/continuation.md)

## Sampled map and reproduction

[수치만] There are 397 energies and 501 overlaps per energy, totaling 198,897 sampled rates. The signed compact gap is minus the numerically greatest excess on [.1,.9998], comparing endpoints and grid-detected interior maxima refined in one dimension. The table also records the interior crest separately when detected. Direct quadrature over independent internal and cross fields reproduces 32 selected values including cases with inactive variance multiplier. Solving \(\Delta_q=\Delta_{qq}=0\) by two evaluators gives a local saddle-node near \((.74412311223811,.64893718200536)\), where \(\Delta\simeq-.0009249680,\ \Delta_{eq}\simeq2.49,\ \Delta_{qqq}\simeq-.65\). This local feature precedes the certified global crossing. [19 selected energies](representative.csv) · [Entire map](energy-map.csv) · [Bifurcation calculation](summary.log)

| \(e\) | \(J(e)\) | Numerically worst \(q\) on [.1,.9998] | Signed compact gap |
|---:|---:|---:|---:|
| .68 | .11833544 | .100000 | \(2.5806\,10^{-5}\) |
| .70 | .09601321 | .100000 | \(1.7815\,10^{-5}\) |
| .72 | .06737888 | .100000 | \(1.0657\,10^{-5}\) |
| .74 | .03243940 | .100000 | \(4.4712\,10^{-6}\) |
| .74564 | .02144011 | .100000 | \(2.9079\,10^{-6}\) |
| .74564467 | .02143079 | .74755106 | \(5.2236\,10^{-9}\) |
| .74564468 | .02143077 | .74755144 | \(-1.9504\,10^{-9}\) |
| .747 | .01871181 | .78022413 | \(-.001067744\) |
| .750 | .01258871 | .82731446 | \(-.003989192\) |

[구간산술 인증] From this directory use Python with NumPy, SciPy and python-flint 0.8.0. Floating proposals and CSV display endpoints do not enter arithmetic decisions without directed re-evaluation. 

~~~sh
python -B scan.py
python -B cover.py
python -B contact.py
python -B alternate.py
python -B summary.py
python -B center/central.py
python -B center/recheck.py
~~~

[수치만] The compressed raw grid is in pair-grid.csv.gz and the rotated conditional-integral test is in independent.csv. The energy-map.csv and representative.csv tables distinguish compact and punctured extrema. The logs correspond to their scripts, with middle.log belonging to cover.py. [Source review](../sources/E.md) · [Dated log](LOG.md) · [Digests](sha256sums.txt)
