# Bounds for the zero-margin SK stable count

[증명] Let \(Y_n(e,r)\) count configurations of the hollow Gaussian SK model that are stable under each single-spin flip and have \(H/n\in(e-r,e+r)\). The table gives lower and upper exponents in probability with arbitrarily small positive slack, as well as bounds for \(\mathbb E\log(1+Y_n)/n\). The limit in \(n\) precedes \(r\downarrow0\). Existence of a single limiting value in the open correlated region is not assumed.

[구간산술 인증] The table contains 47 depths. At the exact critical depth the value is the annealed exponent. At the other end the two monitored decimals .76317 and .7632 strictly exceed a directed upper on the true ground depth, so their local counts vanish with high probability. Between these endpoints the following entries are directional bounds. [Data](table.csv)

| Depth | Lower, rounded down | Upper, rounded up | Upper minus lower, rounded up |
|---|---:|---:|---:|
| .673 | .124647864 | .124652324 | .000004460 |
| .70 | .096013210 | .100315954 | .004302743 |
| .74 | .032439401 | .055272745 | .022833344 |
| .750 | .010292236 | .041752495 | .031460259 |
| .7528 | .004797718 | .038067473 | .033269755 |
| .755 | .004127898 | .034736975 | .030609076 |
| .757 | .002890363 | .031827133 | .028936770 |
| .7578 | .002907048 | .030650817 | .027743768 |
| .758 | .002603888 | .030355623 | .027751734 |
| .75805 | .002528086 | .030281754 | .027753668 |
| .76 | 0 | .025233672 | .025233672 |
| .762 | 0 | .013000877 | .013000877 |
| .763 | 0 | .003560242 | .003560242 |
| .763166 | 0 | .000122787 | .000122787 |
| .76317 | 0 | 0 | 0 |
| .7632 | 0 | 0 | 0 |

[구간산술 인증] At each point the builder evaluates the variance prescription \(v=2-2e\) only where a global pair proof is available. From the variance-cap contact through .74574 it uses the proved gate on moments through order four. For six older translated families and ten positive-margin moment families it evaluates \(J(L)+L^2-e^2=J(R)+R^2-e^2\) only on the **closed** interval \([L,R]\) of that family, taking the greater certified intercept across both endpoints. It checks all applicable families at shared endpoints. Five additional quartic-field families use the same intercept rule on intervals starting at .75, with right endpoints .7505, .752, .7522, .7526 and .7528. At exactly .75 the independent directed one-state audit improves the lower to .010292236578624. The builder keeps this isolated refinement separate from interpolation and compares it with all eligible continuous constructions. At .75, .7507, .7522, .7526 and .7528 the source enclosures reject stronger claims for the calculated trials. [Five quartic families](../strong-lower/segments.csv) · [Independent check at .75](../strong-lower-audit/AUDIT.md). [Variance contact](../../map/METHODS.md) · [Moment restriction](../../refinements/PROOF.md) · [Six families](../../translated/certified-segments.csv) · [Ten families](../lower/primary-bounds.csv)

[구간산술 인증] The upper takes the minimum of the earlier C bounds, the angular and common-band trials, the finite-temperature pressure trials and the power bound at the ground. For the latter insert an upward-enclosed zero-temperature ground trial. Below that cutoff the cube of each displayed rounded power bound is checked against its squared rational right-hand side. Above the cutoff an open interval misses all states with high probability. The .74 and .75 common-band tests reduce their angular bounds by .00013 and .00025. The continuous upper on [.755,.760] additionally deducts .00018 from the scalar value. The refined endpoint entropy inequality uses the analytic factor \(U^{1/3}\) in the shell power. The three entropy-decoding point bounds and their corresponding improved pressure trials enter at the respective depths; the pressure trials also apply at other depths by linearity. [Common-band bounds](../band-upper/PROOF.md) · [Thermal trials](../ground-lower/POINTS.md) · [Boundary power](../ground-lower/LOW_T.md) · [Directed ground upper](../ground-ceiling/PROOF.md) · [Lower families through .7578](../polynomial-center/PROOF.md) · [Uniform spectral loss](../band-sectors/PROOF.md) · [Entropy decoding](../energy-neighbors/PROOF.md)

[증명] The separate near-critical Rayleigh construction studies the coefficient of loss relative to the annealed exponent as \(e\downarrow e_c\), after the thermodynamic and shrinking-window limits. No explicit right-hand radius and no finite-depth remainder bound from that construction enter this table. The tabulated .673 lower is the variance-gate value. [Near-critical argument](../rayleigh/PROOF.md) · [Curvature cross-check](../krylov-audit/PROOF.md)

[수치만] In the figure the dots represent certified entries. Between them the curves use floating-point evaluations. Translated lower constructions and the corresponding width are drawn on separate intervals at family endpoints, without connecting jumps. A zero lower beyond the last certified family records the bound available here. [Figure](figure.png)

[구간산술 인증] From this directory run the following command with Python, SciPy, NumPy and Matplotlib, keeping assertions enabled. The source certificate files and their dependency modules from E are read-only inputs. The resulting CSV column \(\texttt{width_upper}\) is the width of this pair of explicit bounds. At the critical row its exact value uses equality of the two exponents, with separate outward enclosures for their common value. [Builder](build.py)

~~~sh
python -B build.py
~~~

[증명] [구간산술 인증] The sixth-degree law with positive margin and two Gaussian residual gates covers the entire interval [.7578,.75805], including both endpoints. A genuine feasible pair of the same translated law appears at .758066. The numerical tangency around .75806282 is a local stationary tracking result. At .760 the decoder is combined with a joint tree of thermal neighbors, and at .762 and .763 the scalar decoder is evaluated on refined Parisi trials. [Lower and its limitation](../e758-frame/upward/PROOF.md) · [Joint thermal pressure](../replica-neighbors/SEEDED.md) · [Endpoint entropy bound](../terminal-entropy/PROOF.md)
