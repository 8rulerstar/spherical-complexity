# Quartic field and Rayleigh comparison at .757

[증명] At \(e=.757\) the field law on \([.0527,8.5]\) has variable \(t=(x-1.514)/.7\) and density proportional to
\[
 \exp[-(x-.757)^2/2+l t-.124987897809 t^2+.08322t^3-.01485t^4].
\]
The increasing mean equation fixes \(l\) by \(E t=0\). Use the four centered moments of this law and the Rayleigh diagonal gate \(a=-.13848\). Translating the field interval and density by \(2(e'-.757)\) preserves the centered moments. The single-state gated rate satisfies \(J(e')=J(.757)+.757^2-e'^2\). The two-scalar pair entropy formula, GOE conditional covariance and true-expectation to high-probability argument are as in the .755 calculations. [Pair law and covariance](../deep-lower/PROOF.md) · [High-probability transfer](../deep-center/AMPLIFICATION.md)

[구간산술 인증] Two Arb Gauss integrations give \(v=.5508899999999\) within \(9\cdot10^{-14}\), \(J(.757)=.001103898312\) within \(10^{-13}\), and product-local pair coefficient \(-.000899814768\) within \(6\cdot10^{-13}\). The global product comparison at zero has positive determinant slack above .02305. Dropping the Rayleigh gate on the same field law gives positive local coefficient \(+.0365476\). [One-state verifier](p757/single.py) · [Directed output](p757/single.log)

[구간산술 인증] The signed entropy planes cover all admissible row macrostates, both signs of the overlap, and \(.01\le |q|\le .98\). On 102 disjoint interiors with adjacent endpoints, 120,835 accepted leaves and 241,568 nodes bound the pair excess by \(-10^{-10}\). An independent cleared-denominator polynomial verifier certifies strict negativity in 772,736 nodes. The 153 input banks contain 6,946 single-sign logarithmic integrals. An independent floating quadrature recalibrates the law and agrees with all directed values to within \(2.0\cdot10^{-8}\). The primary macro checker fails on a computed box when the required bound at \(q=.895\) is strengthened to \(-.0005\). [Directed method](../deep-lower/MIDDLE.md) · [Global ledger](p757/ledger.log) · [Normalizer comparison](p757/independent-integrals.log)

[증명] The original coarse grid left narrow gaps close to the optimizing macro pair at small overlaps, and the relaxed bound \(\Gamma\le a^2/2\) did not sufficiently constrain the degenerate corner. The revised verifier uses \(-[\inf|\mu_d-a|]^2/(2\sup S)\) when \(S\) can touch zero and its upper endpoint is positive. This remains valid in the zero-covariance limit. Separate entropy planes are fitted at the centers of undecided boxes. Every added plane is subsequently integrated with outward rounding before reuse. These changes retain all boundary points. [Macro verifier](p757/global_box.py) · [Targeted entropy planes](p757/rescue.py) · [Distinct polynomial verifier](p757/recheck.py)

[구간산술 인증] The middle proof also holds for every \(e'\in[.755,.757]\) by concavity of the upper in \(m'=2e'\). For \(S>0\) the upper is bounded by its value at \(m_*=1.514\) plus \((m_*-1.51)\max(0,-d_m)\), with the derivative in the .755 argument. When an interval crosses the degenerate boundary, take the infimum of \(|\mu_d-a|\) over the enlarged \(m'\)-box directly. The translated verifier covers the same 102 intervals in 241,710 nodes. The lower at \(e'=.755\) from this profile is therefore \(J(.755)>.0041278983\) once the companion central and terminal estimates are applied. [Translated checker](p757/translated.py) · [Translated results](p757/translated-early.log)

The central proof and the conditional-partner proof cover the adjacent overlap ranges in the companion notes. For the raw count their auxiliary moment gates can be imposed simultaneously because the one-site tilted law puts probability tending to one on each of the finitely many added empirical gates. On each pair range one can drop any surplus gates.

    python -B single.py
    python -B check_integrals.py
    python -B ledger.py
    python -B translated.py tile-*.log
    python -B recheck.py tile-*.log
    python -B recheck.py --translate tile-*.log

Run these commands from p757. Each tile log contains the exact entropy bank names used for that slab. The multiplier and outward-normalizer tables are the two files with that bank name. Changing the input of plane_integrals.py to one of these bank names regenerates the corresponding directed normalizers.

[증명] In the notation \(k=1-v/2-am+a^2,\ h=(1-a^2)/2,\ B=-a\sqrt v\), the optimized \(q^2\) coefficient factors as
\[
 \frac{v[v-(2-m)(1-a)][(2+m)(1+a)-v]}{8(kh-B^2)} .
\]
Clearing the denominator gives polynomials of individual degrees at most \(2,2,4\) in \(m,v,a\). An exact \(5\)-by-\(5\)-by-\(7\) product of rational interpolation points verifies equality identically. Changing \(1-a\) to \(1+a\) fails on this evaluator. In the parameter neighborhood at issue the second bracket and denominator are positive. Thus strictly negative curvature is equivalent to \(v<(2-m)(1-a)\). [Exact verifier](curvature.py) · [Output](curvature.log)

[증명 / 구간산술 인증] A six-term polynomial one-site tilt with eight moment gates and a Rayleigh diagonal gives \(J(.7578)\in .00167852328\pm 4.65\cdot10^{-12}\). Translating this field law supplies the lower \(J(.7578)+.7578^2-e'^2\) throughout \([.757,.7578]\). The independent full-macro middle comparisons use 120 slabs and 4,552 directed signed integrals. Their fixed endpoint and continuum comparisons both meet the companion terminal and central results. [Complete calculation and replay commands](polynomial/PROOF.md)
