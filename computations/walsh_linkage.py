"""Intersections on the normalized surface with two cubic pencils."""

from itertools import product
import sympy as sp

# Two fibers and the diagonal after choosing the origins. The Poincare class
# is the diagonal minus both coordinate fibers.
GRAM = sp.ones(3)-sp.eye(3)
F, G, DIAGONAL = sp.eye(3).columnspace()
POINCARE = DIAGONAL-F-G
N = 3*F+3*G+POINCARE


def intersection(a, b):
    return (a.T*GRAM*b)[0]


def residual_degrees():
    rest = N-F
    if intersection(rest, G) != 2 or intersection(rest, F) != 3:
        raise AssertionError('unexpected ruling degrees')
    met = intersection(rest, rest)//2
    return [[intersection(N, rest)], [met+1, met+2]]


def possible_degrees():
    """The selected ruling maps isomorphically, others can contribute in threes."""
    degree = intersection(N, N)
    values = {1}
    for row in residual_degrees():
        for flags in product([0, 1], repeat=len(row)):
            used = [q for q, on in zip(row, flags, strict=True) if on]
            if all(q % 3 == 0 for q in used):
                values.add(1+sum(used)//3)
    return sorted(values), [x for x in sorted(values) if degree % x == 0]


def polarization():
    a = intersection(N, F)
    b = intersection(N, G)
    d = intersection(N, N)//2
    return [n for n in sp.divisors(d) if d % n**2 == a % n == b % n == 0]


if __name__ == '__main__':
    print('Square and residual degrees:', intersection(N, N), residual_degrees())
    print('Degrees before and after divisibility:', possible_degrees())
    print('Possible first elementary divisors:', polarization())
