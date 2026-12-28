"""Exact checks for the three contact directions on a diagonal quartic.

The non-splitting test uses the parity of exponents modulo the relations
X_i^2 = l_i on the line of squares. These equations are monic in distinct
variables, so the sixteen square-free monomials form a free module basis.
"""
from itertools import combinations, product
from math import prod

from sympy import expand, symbols


r = symbols("r0:4")
x = symbols("x0:4")
indices = set(range(4))
pairs = tuple(combinations(range(4), 2))
directions = pairs[:3]


def move(point, direction):
    return tuple(-value if i in direction else value for i, value in enumerate(point))


def gamma(point):
    return sum(point[i] * point[j] * prod(r[k] for k in indices - {i, j})
               for i, j in pairs)


def contact():
    for direction in directions:
        reverse = move(x, direction)
        i, j = direction
        k, m = sorted(indices - set(direction))
        first = r[j]*x[i] + r[i]*x[j]
        second = r[m]*x[k] + r[k]*x[m]
        assert expand(gamma(x) - gamma(reverse) - 2*first*second) == 0
        for step in directions:
            if step != direction:
                point = dict(zip(x, move(r, step)))
                assert first.subs(point) == second.subs(point) == 0
    return [expand(gamma(move(r, step))) for step in ((), *directions)]


def obstruction():
    # A lift through V_0 times the quadratic sections can only involve
    # a square times a quadric, hence at most two odd exponents.
    parity = set()
    for i, j, k in product(range(4), repeat=3):
        exponents = tuple((i, i, j, k).count(n) for n in range(4))
        parity.add(tuple(n % 2 for n in exponents))
    target = (1, 1, 1, 1)
    assert target not in parity
    assert all(prod(move(r, step)) == prod(r) for step in directions)
    return len(parity), max(map(sum, parity))


def collisions():
    # The three directions on a single orbit are the nonzero elements of F_2^2.
    result = set()
    for a, b in combinations((1, 2, 3), 2):
        for p in range(4):
            for q in range(4):
                edge1 = {p, p ^ a}
                edge2 = {q, q ^ b}
                common, = edge1 & edge2
                missing, = indices - (edge1 | edge2)
                assert common ^ missing == a ^ b
                div = tuple(sorted((*edge1, *edge2)))
                result.add(div)
    return len(result)


if __name__ == "__main__":
    w = prod(r)
    assert contact() == [6*w, -2*w, -2*w, -2*w]
    print("vertex coefficients", [int(c / w) for c in contact()])
    print("parities in the lifting space, maximal weight", obstruction())
    print("half divisors distinguished by missing and doubled vertex", collisions())
