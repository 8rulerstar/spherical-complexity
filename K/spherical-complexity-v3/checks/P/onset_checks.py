"""Exact rational dual-jet and two-band power checks. Standard library only."""
from fractions import Fraction as Q

D = 6 * Q(3, 10)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def project(v):
    return tuple(a if i < 2 else Q(0) for i, a in enumerate(v))


def jet_cov(u, v, left, right):
    x, y = project(u), project(v)
    z, w = project(left), project(right)
    q, t = dot(u, v), dot(x, y)
    return D * (q**5 * dot(left, right) - t**5 * dot(z, w)
                + 5 * (q**4 * dot(left, v) * dot(u, right)
                       - t**4 * dot(z, y) * dot(x, w)))


def tensor_derivative(u, v, left, right):
    # Ordered six slots: choose the differentiated slot on each side, then
    # factor the ordered tensor sum using scalar products in each slot.
    def homogeneous(a, b, d, e):
        result = Q(0)
        for i in range(6):
            for j in range(6):
                product = Q(3, 10)
                for k in range(6):
                    product *= dot(d if k == i else a, e if k == j else b)
                result += product
        return result
    return homogeneous(u, v, left, right) - homogeneous(
        project(u), project(v), project(left), project(right))


def check():
    u = (Q(3, 5), Q(0), Q(4, 5), Q(0), Q(0))
    v = (Q(9, 25), Q(12, 25), Q(0), Q(4, 5), Q(0))
    axes = tuple(tuple(Q(i == j) for i in range(5)) for j in range(5))
    assert dot(u, u) == dot(v, v) == 1
    assert dot(u, v) == dot(project(u), project(v)) == Q(27, 125)
    for directions in ((u, v), (u, u), (v, v)):
        for left in axes:
            for right in axes:
                block = jet_cov(*directions, left, right)
                assert block == tensor_derivative(*directions, left, right)
    # Strengthening to zero correlation at zero exterior overlap fails even
    # when both probed transverse gradients are perpendicular to both roots.
    probe = axes[-1]
    witness = tensor_derivative(u, v, probe, probe)
    assert witness == D * Q(27, 125)**5
    assert witness > Q(8, 10000)
    # A second false strengthening excludes the rank-one derivative term.
    strengthened = D * (dot(u, v)**5 * dot(axes[3], axes[2])
                        - dot(project(u), project(v))**5
                        * dot(project(axes[3]), project(axes[2])))
    actual = tensor_derivative(u, v, axes[3], axes[2])
    assert strengthened == 0 < actual

    # Use exact powers to check all endpoint balances in the proof.
    e, w = Q(41, 10), Q(26, 5)
    eta_error = 3 + 3 * e / 4
    exponents = dict(
        relative_hessian_rank=3 * e / 2 - 6,
        one_point_smear=1 + w - 6,
        tensor_typical_linear=eta_error - 6,
        pair_inverse=8 - 3 * w / 2,
        pair_exterior=5 - e / 4 - 3 * w / 4,
        pair_shift=2 * eta_error + 3 - e / 4 - 3 * w / 4,
    )
    assert min(exponents.values()) == Q(3, 40)
    assert exponents["pair_inverse"] == Q(1, 5)
    # Test an actual numerical majorant term for an inner band made too thin.
    # delta = 2^-40 keeps all quarter/tenth exponents integral.
    delta = Q(1, 2**40)
    def ratio(width_power):
        power = 5 - e / 4 - 3 * width_power / 4
        assert (40 * power).denominator == 1
        return Q(2) ** -int(40 * power)
    assert ratio(w) == Q(1, 8)
    assert ratio(Q(11, 2)) == 64
    print("Independent derivative entries compared: 75.")
    print("Zero exterior overlap control: transverse derivative covariance =", witness)
    print("Drop rank-one term control: true minus proposed =", actual - strengthened)
    print("Rational exponents:", {k: str(v) for k, v in exponents.items()})
    print("Exterior majorant at delta =", delta, ":", ratio(w),
          "versus", ratio(Q(11, 2)), "for a thinner band.")


if __name__ == "__main__":
    check()
