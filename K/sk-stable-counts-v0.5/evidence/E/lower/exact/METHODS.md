# Four energy slices of the variance-capped SK count

[증명] Use the SK normalization, bridge lemma and margin amplification in [the accompanying proof](../continuation.md). Fix one of the depths below, write $m=2e$, and count spins with $h_i\ge0$, $|e_x-e|<\eta$, and $v_x\le v$ where $v_x=n^{-1}\sum_i(h_i-2e_x)^2$. With $n\to\infty$ and then $\eta\downarrow0$, the normalized log count (using $\log(1+Z)$) converges in probability to the displayed single-state exponent. The same holds in expectation since the normalized log is bounded. Both $v=2-m$ and $v=2-m-.03$ are certified. The larger-cap table also gives lower bounds for the unrestricted stable count. It does not supply the matching unrestricted upper bound.

| $e$ | $s(0,e,2-m)$ | $U^{(4)}(0)/24$ | Central boxes | Middle boxes | $s(0,e,2-m-.03)$ |
|---:|---:|---:|---:|---:|---:|
| .69 | .107965885 | −.22235904 | 114 | 451 | .104960178 |
| .70 | .096013211 | −.18221858 | 126 | 455 | .091625740 |
| .72 | .067378879 | −.10903990 | 148 | 464 | .060065842 |
| .74 | .032439402 | −.04619865 | 315 | 496 | .021950555 |

[구간산술 인증] The interval radius of each displayed entropy is below $6\cdot10^{-10}$ and that of each quartic coefficient is below $5\cdot10^{-9}$. Negative coefficients refer to the certified upper trial $U$. The output logs give individual enclosures, controls and the largest upper endpoint in each region. The extra-slack certificate uses 64 central boxes and 480, 480, 481, 483 middle boxes, in the order of the table.

## Scalar and pair parameters

[증명] Let $r(t)=\phi(t)/\Phi(t)$. For prescribed $m,v$ find $t$ by
$$\frac{1-r(t)(t+r(t))}{(t+r(t))^2}=\frac{v}{m^2}.$$
Put $B=(t+r(t))/m$, $l=tB-e$, $g=(1-B^2)/2$, $M=m^2+v$. The one-state density on $x\ge0$ is proportional to $\phi(x-e)\exp(lx+gx^2)$; the displayed scalar equation gives its prescribed moments. Its log normalizer is $J_1=-e^2/2-\log B+t^2/2+\log\Phi(t)$, and $s=\log2-e^2/2+J_1-lm-gM$. Opposite strict signs at the endpoints of the input bracket prove existence; strict positive definiteness of the covariance of $(x,x^2)$ proves uniqueness of the moment-matched exponential-family parameters. The log-concave site restriction has $g<0$ at these parameters.

[증명] For block correlation $r=\pm q$, weight $w=(1+r)/2$, free shift $a$, and two canonical multipliers $(l',g')$, define $J$ by integrating $\exp[l'(X+Y)+g'(X^2+Y^2)]\mathbf1_{X,Y\ge0}$ under the Gaussian with means $a$, variances 1 and correlation $r$. Set
$$v_\pm=\frac{1\pm r}{1-2g'(1\pm r)},\quad \sigma^2=(v_++v_-)/2,\quad R=(v_+-v_-)/(v_++v_-),\quad d=a/(1+r)+l',\quad h=dv_+,\quad T=h/\sigma.$$
Completing squares gives
$$J=-a^2/(1+r)-\tfrac12\log[(1-2g'(1+r))(1-2g'(1-r))]+d^2v_++\log p(T,R),$$
where $p(T,R)=\Pr(Z_1\le T,Z_2\le T)$ for standard normals with correlation $R$. The tilted mean of each coordinate is $h+v_+p_T/(2\sigma p)$. For $G(a)=-a^2/2+wJ$, Gaussian convolution of the log-concave weight gives $G''\le-1$ since $g'\le0$; $G'=h+v_+p_T/(2\sigma p)-2a$. The elementary concavity bound $\sup G\le G(a)+G'(a)^2/2$ holds for any choice of shift. Add the two corrected block bounds to $\log2+H((1+q)/2)-2l'm-2g'M-2s$ to obtain $U(q)$. This upper bounds the constrained pair excess. Independent energy windows are admissible, with the gate-width correction described below. A pair of shared multipliers suffices for an upper bound even if the exact optimum allowed separate multipliers.

## Exact cancellations in the central region

[증명] At $q=0$ both shifts coincide with $e$ and both multipliers coincide with the single-state ones. The two row corrections vanish and $U(0)=0$. Symmetry interchanges the blocks at $q\mapsto-q$, so the odd derivatives at zero vanish exactly. Holding $l,g$ fixed, differentiating the Gaussian density gives $G_{aa}=-(2-v)$ and mixed overlap-shift derivatives $+ev,-ev$ at the two shifts. The implicit derivatives of the optimizing shifts are consequently $\pm ev/(2-v)$. The central shift trials match both these derivatives. Their distance to the exact optimizing shifts is $O(q^2)$; the shift in $G$ and the nonnegative tangent corrections are both $O(q^4)$. Thus $U''(0)$ is the curvature of the optimized canonical objective. The canonical multipliers have zero linear derivatives along the trial and their second derivatives make no contribution to the curvature because the two moment equations give zero gradient in both multipliers at $q=0$. Explicitly,
$$U''(0)=\frac{v(2-v+m)}{2-v}(m+v-2).$$
This proves exact disappearance of the constant, linear, quadratic and cubic terms at $v=2-m$. In the tighter-cap test the quadratic term is strictly negative. The recorded zero-containing Taylor enclosures are consistency checks only; exact vanishing follows from the identities.

[증명] In the cap computation take $a_\pm=e\pm evq/(2-v)+c_zq^2$, $l'=l+c_lq^2$, and $g'=g+c_gq^2$. Each coefficient in cap-taylor.csv is one fixed decimal rational per energy. The verifier tests $g'\le0$ on every box. It proves $U^{(4)}(q)/24<0$ on $0\le q\le.10$. By Taylor's formula this gives $U(q)<0$ for $0<q\le.10$ at criticality. In the tighter-cap computation take $c_z=c_l=c_g=0$ and certify $U''(q)<0$ for $0\le q\le.04$. The middle region uses a different constant admissible trial on each of the original mesh intervals of length $.002$. Each subinterval uses a centered value enclosure plus an interval derivative times the offset. The endpoint where the two spin configurations coincide up to sign is included by Hamming counting: at $\delta=(1-|q|)/2\le.001$ the number of partners per spin is at most $2\exp(nH(.001)+o(n))$ and $H(.001)<s/2$ is verified in each case. Evenness handles negative overlaps.

## Directed calculations and tests

[구간산술 인증] Python-flint 0.8.0 with FLINT 3.3.1 evaluates real and complex balls with 105-bit working precision. The two-variable orthant value is obtained from
$$p(T,R)=\Phi(T)-\pi^{-1}\int_0^{\sqrt{(1-R)/(1+R)}}\frac{\exp[-T^2(1+x^2)/2]}{1+x^2}\,dx.$$
The identity follows from $p(T,1)=\Phi(T)$ and the Gaussian density formula for $p_R$. It uses a meromorphic integrand with no pole on the real segment. The certified complex-ball integration returns a containing ball; failure, nonfinite output or lack of a strictly positive lower endpoint forces subdivision or a failed run. Monotonicity of $p$ in $T$ and $R$ encloses its values over every rectangular interval by its two opposite corners. For higher derivatives the checker propagates the power series from
$$dp=2\phi(T)\Phi(T\sqrt{(1-R)/(1+R)})\,dT+
\frac{\exp[-T^2/(1+R)]}{2\pi\sqrt{1-R^2}}\,dR.$$
All interval tests use the ball before conversion to display precision. The endpoints stored as $1000q$ are integers or binary rationals; the interval for $q$ itself is formed by directed division by 1000. The program checks that accepted boxes touch exactly and cover the desired sequence, and compares each trial upper with zero directly.

[증명] A separate control tests an inequality concerning the actual rate, independently of the upper trials. In each agreement block and disagreement block use the attainable product law of two independent draws from the prescribed single-site law, with both Gaussian shifts set to $e$. This is an exchange-symmetric feasible trial with the correct global moments. When the variance saturates, contract both coordinates slightly toward their common mean then take the limit. The Gaussian bridge sum has mean zero under this trial, and a local density comparison at bounded bridge totals has only polynomial cost, as in the [primal pair proof](../../pair-law/PROOF.md). Averaging the bivariate Gaussian likelihood ratio in the two blocks gives the lower bound
$$\Delta(q)\ge H((1+q)/2)-\log2-\tfrac12\log(1-q^2)-\frac{vq^2}{1-q^2}.$$
Indeed each centered coordinate $X-e$ has second moment $v+e^2$, their product mean is $e^2$, and the weighted mean of the signed correlation is $q^2$.

[구간산술 인증] The altered inequality $\Delta(.001)+.000001<0$ returns FAIL in all eight runs, with a strictly positive certified lower endpoint from that product law. A second altered test lowers the proposed upper bound for the central curvature or central quartic by less than $.001$ and proves it false by evaluating the same quantity at zero. These controls check distinct quantities.

## Energy, norm and margin slack

[증명] At a fixed cap point the finite central cover has a strict fourth-derivative gap. A sufficiently small change to positive $b$ and $v'=v-\epsilon$ preserves this gap, using the same $c_z,c_l,c_g$ and the moment-matched single-state $l,g$ and updated shift derivatives for that $b,v'$. The central identities continue to hold, now with strictly negative quadratic curvature since $m+v'-2<0$. The strict middle and Hamming gaps also persist by finite compactness. At these perturbed parameters the covariance of $(h,h^2)$ remains nonsingular. The shifts, orthant probabilities and all required derivatives depend smoothly on $b$ by Gaussian integration on a translated quadrant. The same argument applies directly to the negative-curvature cases.

[증명] The one-state weighted count is gated around $(m,m^2+v')$. In its squared moment, replacing both canonical weights by the central dual trials costs $O(\eta q^2)$ in normalized log because $l'-l,g'-g=O(q^2)$ and the two moment windows are imposed separately on each replica. With fixed $\epsilon,b>0$, choose the gate width small compared with the now strictly negative quadratic curvature. The bridge prefactor $O(n^{-1/2})$ and Gaussian overlap-mesh sum then bound the second moment by a constant times the squared mean. The middle region has fixed slack against the gate-width cost, and the Hamming bound covers all remaining finite-size overlaps. The weighted Paley–Zygmund bound yields positive probability of exponentially many gated spins with positive margin and room inside the final energy and norm windows. The order statistic in [the concentration proof](../continuation.md) raises this to probability tending to one. Taking $\epsilon,b\downarrow0$ and shrinking the final windows gives $s$ as a lower exponent. The single-state exponential Markov bound at $g<0$ gives the matching upper bound. If the finite cap is evaluated at the actual depth $e_x$, take the final energy window small relative to the variance slack before passing to the limits.

[증명] One may additionally impose a shrinking weak neighborhood of the displayed single-site law, with the moment gates giving a $W_2$ neighborhood basis. For each fixed finite list of bounded Lipschitz functions, the expected weighted contribution outside any prescribed tolerance is exponentially negligible by conditioning on the one-state Gaussian shift. Outside a neighborhood of $e$, strict shift concavity gives exponential decay; inside, independent row draws concentrate their bounded averages about their continuous means. The surviving count still has the same Paley–Zygmund estimate. Include test-average slacks among the branches of the order statistic. Their Gaussian gradient norms are at most $\sqrt{2/n}$ times their fixed Lipschitz constants by the row covariance operator norm; dividing slack by a fixed positive constant preserves the sign. Afterwards send $b,\epsilon$ to zero and the law neighborhood to its center. No infinite family of tests enters the finite-dimensional concentration argument.

## Replay

[구간산술 인증] In a Python environment with python-flint==0.8.0, run the following in this directory. NumPy and SciPy are needed only to regenerate decimal trial proposals. The two stored proposal tables and the central coefficients suffice for the verification. The proposal optimizer has no role in the interval conclusions.

```sh
python -B verify.py
python -B cap_verify.py
```

[구간산술 인증] The files `run-*.log` and `cap-run-*.log` are the captured runs. The two box families give a value of the curvature, quartic coefficient or pair upper at each accepted panel. The value column is for display; rerunning the proof checks rigorous interval inequalities before printing. Run `python -B trials.py` and `python -B cap_trials.py` to regenerate floating proposals. The one-state and pair model are common to [the companion pair computations](../../pair/METHODS.md).
