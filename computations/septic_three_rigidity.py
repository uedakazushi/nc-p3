"""Finite ingredients in the comparison of the signed curves."""
from itertools import permutations, product

import sympy as sp
from septic_three_line import auxiliary, d, double_points, v


def vectors():
    return [a for a in product(range(-2, 3), repeat=3) if sum(x*x for x in a) == 4]


def reflection_classes():
    w = [sp.ImmutableMatrix(3, 3, lambda i, j: signs[i]*int(perm[i] == j))
         for signs in product((-1, 1), repeat=3) for perm in permutations(range(3))]
    mirrors = {m for m in w if (m-sp.eye(3)).rank() == 1}
    sizes = []
    while mirrors:
        a = next(iter(mirrors))
        group = {b*a*b.T for b in w}
        assert group <= mirrors
        sizes.append(len(group))
        mirrors -= group
    return len(w), sorted(sizes)


def invariants():
    b = sp.Poly(auxiliary(d, v), v).monic().all_coeffs()
    c = sp.Poly(double_points(d, v), v).monic().all_coeffs()
    return -b[1]/4, -c[1]/2, sp.cancel(2/(c[2]-4))


if __name__ == "__main__":
    print("twice a unit vector", vectors())
    print("order and reflection classes", reflection_classes())
    print("centroids and recovered modulus", invariants())
