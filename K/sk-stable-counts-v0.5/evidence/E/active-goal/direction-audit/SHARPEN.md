# Reverse-entropy control of the projected mass at .75

[증명 / 구간산술 인증] At \(e=.75\), the local upper complexity satisfies
\[
 \overline s(.75)\le U(.75)-4\cdot10^{-9}<.042002490586930 .
\]
This quantitatively sharpens the common-direction test. It uses the same frequency, upper eigenvalue band and projection as the [direction audit](PROOF.md), with a larger fixed band and a direct use of the reverse entropy. The digits refer to a complexity upper bound. [Directed output](sharpen.log)

[증명] Use \(d=2-2e,\ r=2e-v/d,\ P(x)=(2-x)(1+r^2-rx)/d,\ A=d/(1-|r|)^2\). For \(B=[2-b,2]\) set \(F=\mathbf1_{B^c}/P\) and \(\mu=P\nu\), a probability. Put \(z=E_\mu F-E_\sigma F\), which controls the actual mass of the band after accounting for the reference regular mass in it. At a possible atom of a limiting \(\nu\) on \(2-b\), multiply \(F\) there by the outside fraction of the atom as in the submeasure argument. This leaves the semicircle integrals unchanged. We have \(0\le F\le A/b\) and
\[
 \operatorname{Var}_{\sigma}F\le E_\sigma F^2
 \le \frac{A^2}{\pi}\int_b^4 t^{-3/2}\,dt
 \le \frac{2A^2}{\pi\sqrt b}.
\]
For \(T=1-\operatorname{sign}(z)\theta(F-E_\sigma F)\), \(0<\theta A/b\le1/2\), Jensen's inequality under \(\sigma\) gives
\(D(\sigma\Vert\mu)\ge E_\sigma\log T-\log E_\mu T\). This also holds when \(\mu\) has singular mass by the entropy variational inequality. Using \(\log(1+x)\ge x-x^2\) for \(|x|\le1/2\) and \(-\log(1-\theta |z|)\ge\theta |z|\) yields
\[
 I(\nu)-I_v=\tfrac12 D(\sigma\Vert\mu)\ge
 \tfrac12\left(\theta |z|-\theta^2\,2A^2/(\pi\sqrt b)\right).
\]

[구간산술 인증] Choose \(b=.000015,\ \theta=.000009\) and keep \(|v-v_*|\le .0002\). At \(|z|\ge .0018\) the displayed penalty is greater than \(4.42866465\cdot10^{-9}\), with \(\theta A/b<.445573\). In the complementary case the band mass lies between \(p_v-.0018\) and \(p_v+.0018+2A\sqrt b/\pi\). Using the same shift and damping estimates as for the original direction check changes the predicted cosine by at most .021276. Including the common test tolerance .004 and row and residual fluctuation allowances of .003 each still gives less than .03365, the certified mismatch. The common net overhead is below \(1.023\cdot10^{-7}\) against a single-direction cost greater than \(2.49\cdot10^{-7}\). The conditional residual cost exceeds \(10^{-8}\). The region outside the selected variance slab loses more than \(1.70\cdot10^{-8}\) by convexity. Thus \(4\cdot10^{-9}\) is smaller than each available loss. Compactness, the positive-margin shell transfer and the successive limits are as in the [direction audit](PROOF.md). Inflating the claimed spectral penalty to \(4.5\cdot10^{-9}\) fails with the same entropy test. [Implementation](sharpen.py) · [Output](sharpen.log)

    python3 -B sharpen.py
