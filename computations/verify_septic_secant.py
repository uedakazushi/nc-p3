"""Cauchy summands and cohomology of the secant Koszul complex.

The sheaf and map identifications are proved in septic_secant_sections.tex.
Here the two-variable characters are computed as weight multisets. Bott
sorting on Gr(2, 5) is a separate way to check the flag bundle calculation.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement
from math import prod


def dimension(weight):
    """Weyl dimension for a dominant integral weight (negative entries allowed)."""
    assert all(a >= b for a, b in zip(weight, weight[1:]))
    value = prod(Fraction(weight[i] - weight[j] + j - i, j - i)
                 for i, j in combinations(range(len(weight)), 2))
    assert value.denominator == 1
    return value.numerator


def symmetric(power):
    """Weights of Sym^power(Sym^2 U)."""
    return [(sum(row), 2 * power - sum(row))
            for row in combinations_with_replacement(range(3), power)]


def projective_euler(twist):
    if twist >= 0:
        return symmetric(twist)
    if twist in (-1, -2):
        return []
    assert twist == -3
    return [(-3, -3)]  # R^2 of the inverse cube, det(A)


def split_character(weights):
    """Successively remove the highest GL(2) weight. Return (a,b) for Sym^a U(b)."""
    while weights:
        p, q = max(weights)
        assert p >= q
        yield p - q, -q
        for k in range(p - q + 1):
            weight = p - k, q + k
            weights[weight] -= 1
            assert weights[weight] >= 0
            if not weights[weight]:
                del weights[weight]


def pushforward():
    rows = Counter()
    for a in range(4):
        for b in range(a + 1):
            transpose = tuple((a >= i) + (b >= i) for i in range(1, 4))
            multiplicity = dimension(transpose)
            degree = 2 if b == 3 else int(a > b)
            weights = Counter()
            # Kernel of contraction in relative degree 0, or cokernel in 1.
            for offset in range(min(a - b, 1) + 1):
                for p, q in symmetric(a - b - offset):
                    for r, s in projective_euler(offset - b):
                        key = p + r + 3 * b, q + s + 3 * b
                        weights[key] += (-1) ** (offset + degree)
            assert all(n >= 0 for n in weights.values())
            for power, twist in split_character(+weights):
                rows[a + b, degree, power, twist] += multiplicity
    return dict(rows)


def cohomology(power, twist):
    offsets = (4, 3, 2, 1, 0)
    weight = (twist, twist - power, 0, 0, 0)
    shifted = [a + b for a, b in zip(weight, offsets)]
    if len(set(shifted)) < 5:
        return None
    degree = sum(a < b for a, b in combinations(shifted, 2))
    dominant = [a - b for a, b in zip(sorted(shifted, reverse=True), offsets)]
    return degree, dimension(dominant)


def terms(t):
    result = Counter()
    for (i, j, a, b), copies in pushforward().items():
        group = cohomology(a, b + t)
        if group:
            degree, size = group
            result[i, j, degree] += copies * size
    return dict(result)


def euler(t):
    return sum((-1 if (i + j + k) % 2 else 1) * n
               for (i, j, k), n in terms(t).items())


def main():
    print("Koszul (i,j,power,twist) -> multiplicity", pushforward())
    for t in (1, 2):
        entries = terms(t)
        print("twist", t, "(i,j,k) -> dimension", entries)
        assert all(j + k > i for i, j, k in entries if i)
    # The polynomial has degree at most two. Three values determine it.
    assert [euler(t) for t in range(3)] == [6, 6, 50]
    print("chi(O(t)) = 6 + 22 t(t-1)")


if __name__ == "__main__":
    main()
