# Two checks of the large overlaps at depth .758

[구간산술 인증] For the sixth-degree field law with cutoff .010, mean 1.516, Rayleigh statistic \(-.098\) and squared bond .95853305785124, we separately tested \(.994\le |q|\le 1\) using intentionally wider enclosures of the field coefficients. The centered polynomial coefficient intervals contain the directed root enclosure and the rational input in the main calculation. The pre-bond rate exceeds .00304 as one checks by adding \((\tau-1-\log\tau)/2\) to the post-bond directed single-state lower. A rounded midpoint implementation and a separate outward binary interval implementation each terminate with 204 tiles. Their respective conditional partner upper endpoints .002574796706 and .002575079381 are strictly below .002597857104, the one-body lower with the deliberately coarse pre-bond rate. The smaller flip fractions are bounded by the binary entropy of \(10^{-5}\). The raw estimator at \(f=.003,r=1.4,T=.05\) is enclosed between .0012773781312 and .0013486522552; a .00125 cutoff fails the computed test. [Single law](../e758-frame/shape-proof/single.log) · [Primary replay](primary.log) · [Independent replay and witness](replay.log)

[구간산술 인증] The tighter law-specific construction goes farther, through \(|q|=.990\), with a distinct 2,066/2,068-tile double cover. Only that larger cover meets the middle-overlap certificate at .990. A Cameron-Martin shift of the two residual Gaussian coordinates preserves this cover as the mean is reduced to 1.5156. [Large-overlap proof](../second-tail/PROOF.md) · [Shift costs](../second-tail/bond-translation.log)

From E run

~~~sh
python -B active-goal/second-tail/check.py active-goal/sextic-tail/robust.json
python -B active-goal/second-tail/replay.py active-goal/sextic-tail/robust.json
~~~
