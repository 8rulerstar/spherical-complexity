# Changing the one-site law and measuring two conditional Gaussian statistics

[증명] At \(e=.758\) take the field on \([.010,5.2504]\), \(T=(X-1.516)/.7\), with density proportional to
\[
 \exp[-(X-.758)^2/2+\textstyle\sum_{i=1}^6 c_i T^i],
\quad (c_2,\ldots,c_6)=(-.12793372120103,.07343,-.01947,.004013,-.0004384).
\]
Choose \(c_1\) so that \(ET=0\); the mean is strictly increasing in \(c_1\). Fix the eight standardized empirical field moments, the finitely many clipped moments specified in the companion computation, \(w^\top A w=a=-.098\), and the squared residual length \(\tau=.95853305785124\). Single-state gating at the two scalar coordinates costs \(a^2/4+(\tau-1-\log\tau)/2\). The empirical gates converge jointly under this one-site tilt. [Single-law integrator](single.py) · [Decimal law](law.json) · [Conditional Gaussian proof](../../second-residual/PROOF.md)

[구간산술 인증] The single exponent belongs to \(.00260388867\pm3.03\cdot10^{-12}\), the variance to \(.55005000000\pm1.42\cdot10^{-12}\), and the fourth standardized moment to \(3.2581365893\pm7.71\cdot10^{-11}\). Two integrator orders check opposite signs at the endpoints of the exact mean-root bracket \([.24359201773671805,.24359201773871805]\). The curvature determinant's edge slack \((2-m)(2-a-\tau)-v\) is in \(.00145200000\pm1.42\cdot10^{-12}\). [Directed values](single.log) · [Product center](../../e758-robust-center/)

[증명] For the middle overlaps keep the signed mean \(x\) and product \(y\), the eight moment equalities and the clipped-field inequalities. The empirical entropy trial on each sign block is an arbitrary common degree-eight polynomial in the two individual fields plus a signed linear function of the aligned mean and product. Its normalizers are the compact two-dimensional integrals in the [eight-moment comparison](../../deeper-gate/polynomial/PROOF.md). The clipping criterion, Gram feasibility, and block means remove only physically impossible boxes. All other boxes start from \((x,y)\in[-1,1]^2\). Individual Gaussian trial multipliers can depend on the box, as the underlying conditional exponential moment inequality holds for every admissible choice. The input table of suggested scalar tilts helps choose the trials. Its entries need no accuracy assurance. [Numerical search](planes.py) · [Directed normalizers](plane_integrals.py) · [Directed clipped moments](clipped.py)

[증명] For each parity \(s\), put \(t_s=1+s q,\ D_s=s\sqrt v x/t_s,\ p_s=x^2/t_s,\ R_s=1+s y-p_s,\ E_s=s m x+\sqrt v(1+s y)\). The two-channel conditional Chernoff test has contribution
\[
 \lambda[p_s(m+D_s)+2D_sR_s]+\eta[E_s^2/t_s+D_s^2R_s]
 -\tfrac12\log(1-2\eta R_s)+R_s^2(\lambda+2\eta D_s)^2/(1-4\eta R_s).
\]
Add to the sum \(B_0-2\lambda a-2\eta(v+a^2+\tau)+a^2/2+\tau-1-\log\tau\) and subtract an entropy lower plane. The primary test uses either the Rayleigh gate alone with the single-state cost of the additional norm, or a fixed \((\lambda,\eta)\) with both channel denominators strictly positive. Direct interval evaluation and a midpoint gradient estimate both enclose the whole box. A midpoint estimate uses the same fixed trial at its center and throughout the derivative calculation. [Conditional tests](channels.py) · [Primary checker](global_box.py)

[증명] The independent computation fixes \(\eta\) and optimizes \(\lambda\). The conditional test plus the field contribution has the form \(Z+B\lambda+C\lambda^2\), with \(C=\sum_s R_s^2/(1-4\eta R_s)\ge0\). Given a signed entropy-plane residual \(P\), it suffices to sign \(4C(Z+P)-B^2\). At \(C=0,B\ne0\) a conditional constraint has zero available variance and nonzero residual. At \(C=B=0\) the cleared expression is zero and cannot sign the box. The secondary checker differentiates this polynomialized expression, uses a different subdivision order and chooses \(\eta\) independently by a nearest sampled value, with \(\eta=0\) also available. [Independent checker](recheck.py) · [Replay driver](independent_all.py)

[구간산술 인증] A feasible full-marginal pair at \(q=.9425\) gives excess \(-.000136569\pm9.02\cdot10^{-10}\). Thus the altered global cap \(-.0005\) is mathematically false for this subfamily. The trial is a positive completion of a 512-bin law against the exact prescribed density, with both individual marginal and both Gaussian constraints exact as in the [positive-witness construction](../../e758-middle/PROOF.md). [Trial coefficients](mutant-potential.txt) · [Independent primal evaluator](mutant_witness.py) · [Directed output](mutant-witness.log)

[구간산술 인증] The fixed endpoint's middle comparison covers \(.01\le|q|\le .99\) with 109 adjacent closed slabs. The primary checker accepts 167,550 leaves in 334,991 visited nodes. An implementation that eliminates the Rayleigh multiplier independently visits 747,943 nodes on the same selected slabs. The selected banks use 2,692 signed normalizers across 126 trial sets. An independently calibrated floating quadrature reproduces every logarithm within \(1.76\cdot10^{-8}\) of its directed enclosure. Requiring \(-10^{-10}\) on the \(q=.9425\) test succeeds in 271 nodes; tightening this to the mathematically false \(-.0005\) makes the same checker stop on a computed box. [Slab list](selected.txt) · [Primary coverage](ledger.log) · [Independent coverage](independent-ledger.log) · [Normalizer comparison](independent-integrals.log) · [Actual cap test](control.log)

[증명 / 구간산술 인증] Combined with the [center comparison](../../e758-robust-center/), the [conditional partner comparison](../../second-tail/PROOF.md) and the [raw moment amplification](../../deep-center/AMPLIFICATION.md), these estimates give the local typical count lower \( .002603888666\) at \(e=.758\). For both states impose the finite union of the empirical gates used by the three comparisons. Joint typicality under the planted one-spin law preserves its rate. When bounding pairs at a given overlap, retain only the tests needed by the chosen comparison. The smallest allowed field is .010.

[증명] The middle certificate can also be transferred downward in energy while translating the two support cutoffs and field law by the same shift in \(m=2e\). For fixed \(\eta\le0,\lambda\), the conditional-plus-field test is concave in \(m\), with derivative
\[
 \sqrt v qx/(1-q^2)+\sum_s[\lambda x^2+2\eta s x E_s]/(1+s q).
\]
The entropy planes and clipped-moment conditions stay fixed. The optimized single-Rayleigh score is also concave in \(m\). On boxes touching a singular channel its tangent estimate may be skipped, since the two-channel trial remains available. For the independently cleared formulation \(4C(Z+P)-B^2\), \(C\) is independent of \(m\), \(Z\) is concave and \(B\) is affine. The primary downshift by at most .0004 signs all 109 slabs in 339,575 nodes. [Translated checks](translate.py) · [Translated primary ledger](translated-ledger.log)

Run from this folder with NumPy, SciPy and python-flint. Each selected slab names exactly the decimal trials and directed interval normalizers that it uses. The auxiliary selector chooses among already signed slabs; the replay below uses the pinned selection. To regenerate a directed bank, run plane_integrals.py with its bank name.

    python -B single.py
    python -B clipped.py
    python -B check_integrals.py
    python -B control.py
    python -B mutant_witness.py
    python -B independent_all.py --fresh
    python -B validation.py independent
    python -B translated_all.py
    python -B translated_independent_all.py --fresh
    python -B validation.py translated-independent

[구간산술 인증] The independent translated checker visits 747,961 nodes over the same 109 slabs on \( .7578\le e'\le .758\). Its cleared Gaussian multiplier expression is concave in the translated mean. [Independent translated ledger](translated-independent-ledger.log) · [Verifier](translate_independent.py)
