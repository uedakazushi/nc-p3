"""Two rank-ten Euler tests over Q. No function-field row reduction."""

from itertools import product

import sympy as sp

from verify_klein_center_lift import field_relations, parameters
from verify_klein_elliptic_center import rels
from verify_klein_elliptic_completion import coeffs
from verify_klein_period_four_center import (
    K,
    artinian_quotient,
    commuting_space,
    paths,
    relations_from_gram,
    sample_relations,
)
from verify_klein_two_doublets import gram, cross_blocks, other_completion
from verify_quartic_euler_derivations import check_relations


def second_sample():
    values = tuple(map(sp.Integer, (2, 3, 4, 6)))
    z, a, b = parameters(*values)
    a, b = sp.Matrix(a), sp.Matrix(b)
    u, v = sp.ones(2), sp.Matrix([[1, 1], [1, z]])
    assert b == other_completion(a, *cross_blocks(u, v))
    assert z == -2 and a.det() and b.det()
    w = gram(u, v, a, b)
    assert w.rank() == 6
    data = list(product(K, repeat=4))
    for slot in K:
        mat = sp.Matrix(4, 64, lambda i, j: 0)
        for ix in data:
            a0, a1, a2, a3 = ix
            col = [ix[k] for k in range(4) if k != slot]
            mat[ix[slot], 16 * col[0] + 4 * col[1] + col[2]] = w[
                4 * a0 + a1, 4 * a2 + a3
            ]
        assert mat.rank() == 4
    assert (
        sp.Matrix(
            16, 16, lambda i, j: w[4 * (i // 4) + j // 4, 4 * (i % 4) + j % 4]
        ).rank()
        == 10
    )
    original = relations_from_gram(w)

    # Identify the correct sheet, including the discriminant normalization.
    base = tuple(map(sp.Integer, (5, 2, 3, 7, -2)))
    t = sp.Symbol("t")
    _, (p, m, n), (q, k, o) = coeffs(*base, t)
    f = 7756 + 8856 * t - 22355 * t**2 - 17712 * t**3 + 31024 * t**4
    for disc in (m * m - 4 * p * n, k * k - 4 * q * o):
        assert sp.cancel(7569 * t * t * disc - f) == 0
    assert f.subs(t, 1) == 7569 and sp.discriminant(f, t)
    assert all(sp.sympify(g).subs(t, 1) for g in (p, q))
    for packet in (field_relations(*values), rels(*base, sp.S.One, sp.S.One)):
        assert len(packet) == 4
        for old, new in zip(original, packet):
            source = sp.Matrix([row for _, row in old])
            target = sp.Matrix(
                [[row.get(ij, 0) for ij in product(K, repeat=2)] for _, row in new]
            )
            assert source.rank() == target.rank() == source.col_join(target).rank() == 6
    return original


def check(relations):
    for edge in relations:
        assert all(
            all(not value or (i // 4 ^ (i % 4)) == h for i, value in enumerate(row))
            for h, row in edge
        )
    basis, image = paths(relations, 6)
    assert all(
        [sum(len(basis[p, n, h]) for h in K) for n in range(7)]
        == [1, 4, 10, 20, 35, 56, 84]
        for p in K
    )
    assert [commuting_space(basis, image, h, 0).cols for h in K] == [3, 2, 0, 0]
    check_relations(relations, basis, image)
    artinian_quotient(relations, basis, image)


if __name__ == "__main__":
    assert __debug__
    for fn in (sample_relations, second_sample):
        check(fn())
        print("PASS: Euler test and central quotient", fn.__name__, flush=True)
