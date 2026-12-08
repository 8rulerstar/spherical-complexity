# Positive local complexity between .755 and .757

[증명] [구간산술 인증] The centered quartic law at .757, translated to a fixed \(e\in[.755,.757]\), yields
\[
 \underline s(e)\ge J_{757}+.757^2-e^2,\qquad .00110389831190<J_{757}<.00110389831210 .
\]
The scalar rate is from [the positive-margin row and Rayleigh integrals](../deeper-gate/p757/single.log). In particular the lower at .755 exceeds .00412789831, and at .757 it exceeds .00110389831. Use the order of size, open energy window, then local width from the [raw moment and repair proof](../deep-center/PROOF.md).

[구간산술 인증] This law uses the variable \(T=(h-1.514)/.7\), with truncation to \([.0527,8.5]\) at .757, cubic coefficient .08322, quartic coefficient \(-.01485\), and second Rayleigh diagonal \(a=-.13848\). Its variance lies in \((.5508899999997,.5508900000001)\). Translating the law preserves centered moments and a uniform positive margin. Single-state empirical histogram neighborhoods cost no exponential factor. Use the [Gaussian column law](../deep-center/GAUSSIAN.md) and [isoperimetric amplification](../deep-center/AMPLIFICATION.md) with this law.

[증명] At \(0\le q\le .01\) use the homogeneous decomposition in [the .755 proof](../deep-center/PROOF.md) at the updated parameters, replacing naive interval evaluation by completion of squares. Put \(z=q/u,x=A/u,y=C/u,\ u=\max(q,|A|,|C|)\). The quadratic part is \(-k x^2-2 b x y-h y^2+z(d x+v y)-v z^2\), where \(k=1-v/2-am+a^2,\ b=-a\sqrt v,\ h=(1-a^2)/2,\ d=\sqrt v(m-2a)\). With \(w=h-b^2/k,\ g=v-bd/k\), the exact value is
\[
 -k(x+by/k-dz/(2k))^2-w(y-gz/(2w))^2+
 \big[-v+d^2/(4k)+g^2/(4w)\big]z^2 .
\]
The coefficient in brackets is a supremum of functions affine in \(m\) and hence convex over the translation interval, as \(k,w>0\); its maximum is bounded using the endpoints. The square terms are evaluated on the full interval. The remaining rational part is evaluated after factoring \(u^2\). For example, if \(Q=1-u^2 z^2,\ K=x^2/Q,\ B=y+u^2zK,\ E=-2K+u^2K^2+B^2,\ N=mK+2\sqrt v x(B-z)/Q\), then
\[
 (\Gamma/u^2-G_0)/u^2=
 [a^2(E-E_0)/u^2+2a(N-N_0)/u^2-N^2-(a^2E_0+2aN_0)E]/[2(1+u^2E)]
\]
with \(G_0=(a^2 E_0+2a N_0)/2\). Each divided difference has a polynomial-over-\(Q\) expression regular at zero. [Expression](stable_quadratic.py)

[구간산술 인증] Five homogeneous faces and eight outer rectangles cover all \(q,A,C\) with \(|q|\le.01\); the translated checks take 461 and 358 nodes. Gate removal yields a positive product curvature over .03654. The middle cover has 102 adjacent intervals for \(.01\le |q|\le .98\); the fixed-energy and translated bounds use separate arithmetic replays. For \(.98\le |q|\) the conditional bound counts partners with the required flipped-block energy. The two directed computations agree on 7,605 tiles and with the very small flip-fraction comparison. The common Rayleigh and histogram gates are precisely those in the single-spin rate. Positive and negative overlaps are equivalent by spin reversal. [Central cover](translated.log) · [Middle interval endpoints](../deeper-gate/p757/translated-early.log) · [Independent middle check](../deeper-gate/p757/independent-early.log) · [Terminal proof](../deeper-tail/PROOF.md) · [Terminal replay](../deeper-tail/replay757.log)

[증명] Combining these ranges bounds the shrinking-gate second moment exponent by twice the single-state exponent for each fixed depth. A slowly shrinking gate gives subexponential Paley-Zygmund probability, then Gaussian distance and the short-ball repair give the stated typical bound. The translated families at .755 and .757 join the prior continuous coverage through .7528. Their exponents are lower bounds on the full count.

    python -B active-goal/deeper-center/cover.py inner outer translated control
