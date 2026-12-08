"""Exact corner check of the pair-weight change on diagonal windows."""
from fractions import Fraction as F
from itertools import product


def exact_max(depth, prefix, original, reduced, width):
    original_peak = None
    for signs in product((-1, 1), repeat=2 * depth):
        change = F(0)
        for i, sign in enumerate(signs):
            observation = original + sign * width
            other = reduced if i % depth < prefix else F(0)
            change += (original - other) * observation / 2
            change -= (original**2 - other**2) / 4
        if original_peak is None or change > original_peak:
            original_peak = change
    return original_peak


def claimed(depth, prefix, original, reduced, width, constant=F(1, 2)):
    tail = depth - prefix
    return (constant * (prefix * (original-reduced)**2 + tail * original**2)
            + width * (prefix * abs(original-reduced) + tail * abs(original)))


def main():
    cases = 0
    mutation_failures = 0
    for depth, prefix in [(1, 1), (2, 2), (3, 1), (3, 2), (3, 3)]:
        for original, reduced, width in product(
            (F(-1, 13), F(2, 17)), (F(-1, 13), F(-2, 11), F(3, 19)),
            (F(0), F(1, 97)),
        ):
            peak = exact_max(depth, prefix, original, reduced, width)
            args = (depth, prefix, original, reduced, width)
            assert claimed(*args) == peak
            if claimed(*args, constant=F(7, 16)) < peak:
                mutation_failures += 1
            if prefix == depth and original == reduced:
                assert peak == 0
            cases += 1
    assert cases == 60 and mutation_failures == 54
    print(f"exact maxima matched: {cases}, altered upper bound failed: {mutation_failures}")


if __name__ == "__main__":
    main()
