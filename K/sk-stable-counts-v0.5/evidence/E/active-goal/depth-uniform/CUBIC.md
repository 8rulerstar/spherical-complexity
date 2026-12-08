# Cubic order of the local deficit at the Gaussian SK energy boundary

[증명] In the zero-margin hollow Gaussian SK model, set \(\delta=e-e_c>0,\ D=V(e)-(2-2e)\). There exist \(0<c<C<\infty\) and \(\delta_0>0\) such that
\[
 c\delta^3\le \Sigma(e)-\overline s(e)
 \le \Sigma(e)-\underline s(e)\le C\delta^3
 \qquad(0<\delta<\delta_0).
\]
Here the two local typical exponents use high-probability bounds for counts in open energy windows, sending \(n\to\infty\) before shrinking the window, and then \(\delta\downarrow0\). The proof uses the computer-assisted endpoint overlap comparison at \(e_c\). The constants \(C,\delta_0\) on the counting side are existential. An exact coefficient or equality of the two typical exponents throughout an energy interval does not follow from this statement. The left inequality comes from the Haar angular upper bound, whose leading deficit coefficient in \(\delta\) is \(14.40609703\ldots\). [Angular estimate](../spectral/PROOF.md) · [Critical overlap certificate](../../map/METHODS.md)

## The conditional comparison used below

[증명] Let \(N\) be the number of scalar Lanczos diagonals fixed in the counting event beyond the initial spin diagonal. The frame always includes both spin directions and the initial \(K\) blocks of two residual directions when calculating a tilt on \(K\le N\) diagonals. Write \(W_t^K\) for the two-replica factor
\[
  \exp\{nt\sum_{i=1}^2\sum_{j=1}^K d_{i,j}/2 -nK t^2/2\}.
\]
Each trial uses the same physical event, in which all \(N\) tagged diagonals of each replica are within \(h_0\) of the scalar \(a\) specified below. The trial \(t\) and its depth \(K\) only bound this integral at a given overlap.

[증명] The [terminal polynomial lemma](TERMINAL.md) gives constants \(c_0,C_0>0\) uniform in sufficiently large \(K\). If \(|q|\le c_0/K,\ |t|\le c_0/K^2\), and the base populations lie within their row-data ball of radius \(c_0/K\) at criticality, the good-chart conditional tilt and Gaussian integration of the field fluctuations add at most
\[
 t K v_c^2 q^2
 + C_0(t^2K^3+ |t| K^2 D)q^2+C_0 |t|K^3 q^4 . \tag{1}
\]
This is the bound at zero margin with \(|v-v_c|=O(D)\); positive sufficiently small margins contribute \(C_0|t|K^2 bq^2\) and harmless continuous changes. The chart bound for the real integral is an upper on the part inside the innovation ball. It does not use an unrestricted real-saddle assertion outside that ball. Innovation histories outside it have rate cost at least \(c_0/K^3\) conditional on local row data; outside the row-data chart the base moment fluctuations have rate cost at least \(c_0/K^2\). For the latter split, choose the working constant in \(|q|\le c_0/K\) sufficiently small so populations are well inside their chart. Before any tilt replacement, the actual gated weight \(W_a^N\) on both bad parts is bounded by \(\exp[n(Na^2/2+N|a|h_0)]\). Thus their rate upper relative to the same base row pair pressure is at most
\[
   Na^2/2+N|a|h_0-c_0/K^3 . \tag{2}
\]
A decrease of the constant allows both tails to use this bound. All normalizations in (1) and (2) give prefactors bounded as \(n\to\infty\) for fixed \(N\).

[증명] In a fixed neighborhood of \(q=0\) the base field pair, relative to the canonical one-state mean squared, has upper \(T_2 q^2-c_1q^4\), where
\(T_2=v_c(v-d)+O(D^2)\), \(d=2-2e\). The canonical row-tilt change on the windows alters this by \(O(h_0q^2)\) per site. These estimates follow from the exact second derivative and analytic continuity of the strictly negative critical fourth coefficient. The Gaussian prefactor in the count of spin pairs at fixed attainable overlap is \(O(n^{-1/2})\) on this central region. [Central row rate](../rayleigh/PROOF.md) · [Empirical concentration](../krylov-concentration/PROOF.md)

## All overlaps with one family of configurations

[증명] Choose a fixed small \(\lambda>0\) after the constants below and put
\[
 N=\lfloor\lambda/D\rfloor,\qquad v=V(e)-D/N,\qquad
 v-d=D(1-1/N),\qquad a=-2(v-d)/(N v_c).
\]
The base row multiplier for the variance at zero margin is strictly negative since \(v<V\). For \(D>0\) sufficiently small the real base data in the three regimes below satisfy their required chart conditions, since \(DN\le\lambda\). Write \(C\) for fixed upper constants and \(c\) for fixed positive lower constants whose values can change between estimates.

[증명] Choose a small \(\theta>0\) and consider \(|q|\le\theta/N\). Apply (1) with \(K=N,t=a\) on the good charts. The linear term in (1) adds \(-2v_c(v-d)q^2\), leaving a negative quadratic margin of order \(Dq^2\). The extra quadratic error is \(O(D^2N)q^2=O(\lambda D)q^2\). The extra quartic error \(C D N^2q^4\) is at most \(C\theta^2 D q^2\). Thus choosing \(\theta\) and \(\lambda\) small gives a good-chart upper \(-c D q^2-c_1q^4\). The bad-chart contribution has a strict rate gap: multiplying its positive terms by \(N^3\) bounds \(N^3 D q^2\) by \(C\lambda\theta^2\) and \(N^3 Na^2\) by \(C\lambda^2\). These are absorbed in (2), including enough remaining margin to bound the combined contribution by \(O_N(1)\exp(-cnDq^2)\). This includes zero overlap.

[증명] Choose \(0<\epsilon<\theta/2\) small and set aside a fixed sufficiently small \(q_{\rm cut}>0\). For \(\theta/N\le |q|\le q_{\rm cut}\), take
\[
 J=\lfloor\epsilon/|q|\rfloor,\qquad t=-\alpha q^2 ,
\]
where \(\alpha>0\) is a small constant. The fixed cutoff can ensure
\(J\ge K_{\min}\) for the local lemma and \(\epsilon/(2|q|)\le J\le \epsilon/|q|\le N\). In particular \(J|q|\le\epsilon,\ D J\le\lambda,\ |t| J^2\le\alpha\epsilon^2\). This stays inside both analytic chart radii. Use (1) with these \(J,t\) on the good charts.

[증명] On the actual gates the exact tilt replacement obeys
\[
 \frac1n\log(W_a^N/W_t^J)\le
 \tfrac12 J(a-t)^2+\tfrac12(N-J)a^2+
 [J|a-t|+(N-J)|a|]h_0 .
\]
One obtains this by maximizing the linear difference of the exponents over both replicas' diagonal windows. As \(at\ge0\), the constant part is at most \(Na^2/2+Jt^2/2\). This formula permits negative overlap or either relative ordering of \(a,t\). [Exact finite-window checks](gate_undo.log)

[증명] Temporarily suppress the vanishing window errors. After replacing the tilt on just these \(J\) diagonal gates, the complete good-chart bound is at most
\[
 C D q^2-c_1q^4+\tfrac12N a^2-
 \alpha Jq^4\{v_c^2-\alpha/2
               -C[D J+(1+\alpha)(Jq)^2]\}.
\]
Choose \(\alpha<v_c^2/2\), then \(\epsilon,\lambda\) sufficiently small so the braces exceed \(v_c^2/2\). The negative term is at most \(-c\alpha\epsilon |q|^3\). It absorbs both positive terms uniformly, because
\[
 D/|q|\le\lambda/\theta,\qquad
 Na^2/|q|^3\le C D^2N^2/\theta^3\le C\lambda^2/\theta^3 .
\]
It suffices to take \(\lambda/\theta\) and \(\lambda^2/\theta^3\) small compared with \(\alpha\epsilon\). On the bad charts, retain \(W_a^N\) and use (2) with \(K=J\), without introducing \(t\). The positive terms multiplied by \(J^3\) are bounded by \(C D J (Jq)^2+C D^2 J^3/N\le C(\lambda\epsilon^2+\lambda^2)\). Thus those charts also have a strict gap. The order of choices can be \(\alpha,\theta,\epsilon,q_{\rm cut},\lambda\), in that order, choosing \(q_{\rm cut}\) after \(\epsilon\) and before the final choice of \(\lambda\).

[증명] Away from zero, on \(q_{\rm cut}\le |q|\) outside a fixed Hamming tail, use the existing strictly negative critical comparison for the field moment gates and its persistence on a finite compact cover. Throughout this region one may retain and simply bound \(W_a^N\) by its window upper, as \(Na^2=O(D^3/\lambda)\to0\). At \(|q|\) near one, use direct partner counting with the one-state rate, which tends to the strictly positive \(\Sigma(e_c)\). This is the same compact and endpoint argument as in the [single-diagonal proof](../rayleigh/PROOF.md).

## Undoing the windows and successive limits

[증명] After fixing small \(D>0\), all choices \(K\le N\) above form a finite list. The original mean, variance and diagonal gate widths can be chosen as small positive constants. The cutoff \(\theta/N\) bounds the intermediate overlaps away from zero at this fixed energy, so even the diagonal replacement error of order \((N|a|+J|t|)h_0\) is absorbed uniformly there. At smaller overlaps the unchanged \(a\) induces **zero** diagonal weight-undo error; the only central row-tilt conversion error is \(O(h_0q^2)\). On bad histories the positive width cost can be made smaller than the strict rate gap at fixed \(N\). A strictly positive stability margin \(b\) small enough preserves all comparisons, including the sign of the one-state quadratic multiplier. The inner energy window can be chosen strictly inside any supplied open interval about \(e\). Summing the Gaussian central overlap upper against its binomial prefactor costs a constant at that energy. The compact and intermediate contributions are exponentially smaller. Thus the canonical second moment is bounded by a constant times the square of its mean, permitting positive probability and then the full-cube margin-and-energy order-statistic concentration after dropping the auxiliary gates. The \(N\) matched scalar diagonals for a single state are exactly independent \(N(0,2/n)\) conditional on its initial fields, as required for this normalization.

[증명] At \(b,h_0\downarrow0\) the raw lower exponent at fixed \(e\) is at least \(S(e,v)-Na^2/4\). The row entropy loss is \(O((D/N)^2)\) by the local analytic one-state rate. The diagonal loss is \(Na^2/4=O(D^2/N)=O(D^3/\lambda)\) once \(N\ge\lambda/(2D)\). This proves the counting side of the statement. Combined with the spectral upper it determines the power in these local bounds. It leaves the exact quenched coefficient and the possible separation of the two local limits unquantified.

[증명] An exact rational calculation maximizes the ratio of the two normalized canonical weights at every vertex of three finite diagonal-window cubes, including both signs of \(a-t\). All maxima agree with the displayed window penalty; reducing its quadratic mismatch term fails. [Implementation](gate_undo.py) · [Output](gate_undo.log)

    python3 -B gate_undo.py
