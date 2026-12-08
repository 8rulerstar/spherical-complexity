# Upward translation of the energy-.758 law

[증명] Translate the [centered field profile](../shape-proof/PROOF.md) in the field coordinate by \(\epsilon=2(e'-.758)\), including both support endpoints and every histogram bin. The distribution of \((X-2e')/.7\), the scalar Rayleigh diagonal and the squared-residual gate are fixed. The single-spin rate is \(J(e')=J(.758)+.758^2-e'^2\). The clipped-field tests, polynomials and their directed log normalizers consequently remain valid.

[증명] For given conditional multipliers \(\lambda,\eta\) with \(\eta\le0\), the fixed-multiplier conditional-plus-field expression is concave in the translated mean \(m'\). Its slope at \(m=1.516\) is
\[
 \frac{\sqrt v qx}{1-q^2}+\sum_{s=\pm1}\frac{\lambda x^2+2\eta s x[s m x+\sqrt v(1+s y)]}{1+s q}.
\]
Thus for a given upward range of length \(\delta\) in the mean the additional upper needed is \(\delta\max(0,\partial_m)\). For the secondary verifier, replacing the conditional test by \(4C(Z+P)-B^2\) preserves concavity because \(C\) is independent of the mean, \(Z\) is a concave quadratic, and \(B\) is affine. Trial normalizers use the same centered field law. Where the retained planes are insufficient, the repair step fits an additional tilt and verifies its two signed integrals by outward quadrature before use. [Primary shifted score](upper.py) · [Slope bound](shift_up.py) · [Independent shifted score](cleared.py) · [Supplemental planes](repair.py)

[증명 / 구간산술 인증] At \(e'=.758075,\ q=.9425\), a feasible exact-marginal pair exceeds \(2J(e')\). The standardized copula is piecewise constant relative to the product of the two true marginal densities on a \(1536\)-by-\(1536\) partition. The [positive-completion derivation](../../e758-middle/PROOF.md) fixes both signed block masses and both row marginals exactly, and the two channel diagonal and length equations impose the two individual Rayleigh and squared-length gates. The direct joint-entropy implementation gives \(R-2J=.000005594\pm 7.92\cdot10^{-10}\). A separate Gauss quadrature, entropy convexity bound and conditional Gaussian trial give a lower \(.0000053\pm4.61\cdot10^{-8}\). The former accepts a claimed positive excess and rejects the stronger .000025 threshold for this witness. Thus an upward interval including .758075 cannot have a matching product second moment for this chosen field law and Gaussian pair of gates, including their full-marginal version. [Feasible potential](fine-potential-1536.txt) · [Taylor and exact entropy](positive.py) · [Directed result](positive-.758075.log) · [Independent Gauss calculation](positive_gauss.py) · [Alternate result](positive-gauss-.758075.log)

[수치만] Tracking the symmetric stationary pair after full continuous marginal balancing at 72, 96 and 120 quadrature nodes gives an interior tangency at \(e'= .75806281733155,\ q\simeq .9428581\). The maximum is tracked locally on \(.936<q<.951\). This numerical contact has no claimed global optimality or interval error certificate. [Contact solver](contact.py) · [Three mesh sizes](contact.log) · [Full scan](screen.log)

    python -B screen.py
    python -B contact.py
    python -B fine_witness.py 1536
    python -B positive.py 1536 .758075
    python -B positive_gauss.py 1536 14 .758075
    python -B run.py .75805 primary
    python -B repair.py .75805
    python -B run.py .75805 independent

[증명 / 구간산술 인증] The same exact standardized row coupling and the same negative parity trial continue to violate the product upper through \(e'=.7632\). As a function of \(m=2e'\), the positive channel diagonal satisfies \(\ell_+'=-(\alpha_+^2+\alpha_-^2)/R_+\). Its squared length has derivative \(V_+'=(-2\sum_s B_s\alpha_s-2R_+(D_++\ell_+)\ell_+')/R_+\). The feasible pair's excess derivative is therefore
\[
 \sqrt v qx/(1-q^2)-\ell_+\ell_+'/2-(1-1/V_+)V_+'/2.
\]
The directed derivative is \(.5443\pm.0000368\) throughout the closed interval from .758075 to .7632, and \(V_+\) remains strictly positive. [Derivative test](persistence.py) · [Output and altered bound](persistence.log)

[증명 / 구간산술 인증] Refining the continuous coupling to 3,072 field bins yields a closer upper endpoint for this method. At \(e'=.758066,\ q=.9425\), the actual feasible excess is \(1.470\cdot10^{-6}\pm1.23\cdot10^{-9}\), with \(A=.0875277784,\ C=.7670919382\). The same explicit diagonals and squared-length constraints are used. Its excess derivative over \([.758066,.7632]\) is \(.5443\pm.0000364\) in the mean coordinate. Thus the correlated witness persists on that entire energy interval. [Finer trial](fine-potential-3072.txt) · [Directed excess](positive-.758066.log) · [Derivative](persistence-.758066.log)

[구간산술 인증] A second, Gauss and entropy-convexity calculation on the 3,072-bin law gives the conservative lower \(1.1\cdot10^{-6}\pm5.18\cdot10^{-8}\). It uses a separate feasible selection of the diagonal and squared-length parameters and confirms the sign at .758066. [Separate evaluation](positive-gauss-.758066.log)

[증명 / 구간산술 인증] The shifted middle comparison covers every \(.758\le e'\le.75805\) and \(.01\le |q|\le.99\). Its archived list pins the 112 slabs and all signed entropy banks, including 32 supplemental sets with 302 signed logarithmic normalizers. The SHA256 manifest pins the 316 referenced input tables. The cold primary replay visits 422,352 nodes. Independent tensor integration reproduces the supplemental values to the prescribed tolerance. Combined with the corresponding center and terminal checks, the raw local typical count lower \(J(.758)+.758^2-e'^2\) holds on the entire energy interval, giving a value greater than .002528086166 at .75805. For this fixed field/gate family the end of its connected product-comparison range lies in \([.75805,.758066]\), with the local full-marginal stationary prediction given above. [Pinned slab/plane lists](pinned-banks.txt) · [Input hashes](pinned-inputs.sha256) · [Primary cold replay](pinned-primary.log) · [Signed normalizer re-evaluation](signed-comparison.log) · [Center](../../e758-robust-center/PROOF.md) · [Terminal](../../second-tail/PROOF.md)

    python -B pinned.py primary
    python -B pinned.py independent
    python -B check_extra.py .75805
    python -B positive.py 3072 .758066
    python -B positive_gauss.py 3072 14 .758066
    python -B persistence.py .758066

[구간산술 인증] The independent, denominator-cleared cold replay of the same pinned inputs visits 910,762 nodes on all 112 slabs. [Independent cold replay](pinned-independent.log) · [Per-slab node counts](pinned-independent-nodes.txt)
