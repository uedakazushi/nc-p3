"""Restriction to the trace divisor of the pencil x_0^2, x_1^2 on an elliptic quartic.

Work modulo 1009 on pairs of distinct points of a common fiber.
Both families of planes on the ambient quadric are tested independently.
"""
from itertools import combinations, combinations_with_replacement, islice, product

from flint import nmod_mat

if __package__:
    from .relative_secants import MONOMIALS, P, exterior, points
else:
    from relative_secants import MONOMIALS, P, exterior, points


def equations(a, b):
    # Quadrics on a line, ordered by the coefficients of u^2, uv, v^2.
    xx = [a[i]*a[j] % P for i, j in MONOMIALS]
    xy = [(a[i]*b[j] + b[i]*a[j]) % P for i, j in MONOMIALS]
    yy = [b[i]*b[j] % P for i, j in MONOMIALS]
    return [exterior(xx, xy), exterior(xx, yy), exterior(xy, yy)]


def annihilator(a, b):
    m = nmod_mat([a, b], P)
    basis, nullity = m.nullspace()
    assert nullity == 2 and (m * basis).rank() == 0
    return [[int(basis[i, j]) for i in range(4)] for j in range(2)]


def lines(blocks):
    for point in islice((p for p in points() if all(p)), blocks):
        fiber = [[1]+[v*s % P for v, s in zip(point[1:], signs)]
                 for signs in product([1, -1], repeat=3)]
        yield from combinations(fiber, 2)


def ranks(blocks=5):
    plucker, section, opposite, quadric = [], [], [], []
    for a, b in lines(blocks):
        p = [(a[i]*b[j] - a[j]*b[i]) % P for i, j in combinations(range(4), 2)]
        plucker.append(p)
        quadric.append([u*v for u, v in combinations_with_replacement(p, 2)])
        section.extend(equations(a, b))
        opposite.extend(equations(*annihilator(a, b)))
    return tuple(nmod_mat(m, P).rank() for m in (plucker, quadric, section, opposite))


if __name__ == "__main__":
    print("linear, quadratic, section, opposite", ranks())
