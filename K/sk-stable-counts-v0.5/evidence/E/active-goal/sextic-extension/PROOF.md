# Openness of the translated sextic lower construction

[증명] [구간산술 인증] The positive lower from .7578 persists on an open right neighborhood. An explicit conservative mean shift \(0\le\delta m\le10^{-14}\) suffices, with the same translated one-state exponent \(J(.7578)+.7578^2-e^2\). This tiny radius tests robustness of the proof and is not an estimate of the actual energy threshold.

[증명] In addition to the finite scalar gates, require the empirical one-spin field distribution to approach its entire prescribed law \(\mu\). This condition is already available for the terminal comparison and leaves the one-body rate unchanged. If \(U\) is that field in standardized coordinates, its density is bounded above by \(M\). For any fair or biased sign \(s\) with mean \(q\) and any coupling with the given \(U\),
\[
  1-\frac{(E sU)^2}{1-q^2}=E\operatorname{Var}(U\mid s)\ge\frac1{48M^2}.
\]
Indeed the two possible conditional means cover at most probability \(4Mt\) within distance \(t\) of their union. Integrate \(2t(1-4Mt)\) up to \(t=1/(4M)\). This bound also holds in any limit of the shrinking empirical gates. It prevents the mean derivative of the conditional Rayleigh upper from diverging on physically realizable row laws.

[증명] On the precomputed middle slabs put \(Q=1-q^2,\ K=A^2/Q,\ B=C+qK,\ S=(1-K)^2+B^2\), and \(\mu_R=mK+2\sqrt v A(B-q)/Q\), with \(A,C\) the signed field moments. At fixed centered law and macrostate, the mean derivative of the Gaussian part of the excess is
\[
  \frac{\sqrt v\,q A}{Q}-\frac{(\mu_R-a)K}{S}.
\]
All signed row entropy planes are fixed under translation. Use \(0\le K\le1,\ |B|\le1,\ |A|\le\sqrt Q,\ Q\ge1-.994^2\) and the two-mean inequality above. The derivative in absolute value is bounded by
\[
    \sqrt v/\sqrt Q+
        (1.52+|a|+4\sqrt v/\sqrt Q)(48M^2)^2.
\]
The 512-cell density enclosure gives this bound below 1677. The existing [direct middle comparison](../deeper-gate/polynomial/PROOF.md) bounds the excess by \(-10^{-10}\) on every physically admissible macrostate. For the stated mean shift it spends less than \(1.68\cdot10^{-11}\) of that margin. Centered-law support and all signed macro constraints are unchanged. The separate small-overlap cover encloses the entire shifted mean range. The terminal upper under the opposite Gaussian-mean substitution incurs at most \(.35\delta m+(\delta m)^2/2\) on the retained shift interval, and \(J\) drops by at most \(.7581\delta m\). Beyond that shift interval the previous direct Hamming/shift estimate remains negative. The terminal slack exceeds .00002853. [Terminal variable substitution](../second-tail/PROOF.md) · [Density, curvature and control](transport.py) · [Output](transport.log)

[구간산술 인증] Reusing the original entropy planes directly up to .75781 certified 99 of the 120 middle slabs. The other 21 exhausted their splitting tolerance with these particular planes. This run does not determine the sign on those slabs. The completed analytic transport uses the smaller radius above. [Direct attempt](middle.py) · [Uncertified boxes and ledger](middle.log)
