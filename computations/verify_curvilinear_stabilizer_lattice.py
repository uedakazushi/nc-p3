"""Support-fixing stabilizers of curvilinear three-space data over Qbar.

The input matrices and the normalization arithmetic are exact over QQ.
Smith factors describe geometric roots of unity, not just rational points.
This is a stabilizer calculation; it never certifies AS regularity or that
arbitrary three-space data arise from a finite-edge window.
"""

from math import prod
from collections import Counter
from itertools import combinations_with_replacement
import random

import sympy as sp
from sympy.matrices.normalforms import smith_normal_form

from curvilinear_window_orbits import torus_data, unipotent_chart


def support_stabilizer(lengths, planes):
    """Return the torus lattice and unipotent dimension, modulo three scalars."""
    planes = tuple(sp.Matrix(p) for p in planes)
    if any(v.is_Rational is not True for p in planes for v in p):
        raise ValueError("matrix coefficients must be exact rational numbers")
    pivots, normalized, stabilizer = unipotent_chart(
        lengths, planes, return_stabilizer=True
    )
    _, weights, _ = torus_data(lengths, pivots, normalized)
    h = len(lengths)
    # Set the three constant units on the last factor equal to one. Omit
    # t -> b*t on a length-one factor, where it acts identically.
    columns = [
        4 * a + s for a in range(h) for s in range(4)
        if (s < 3 and a < h - 1) or (s == 3 and lengths[a] > 1)
    ]
    rank_torus = len(columns)
    matrix = sp.Matrix([[w[j] for j in columns] for w in weights])
    if not weights:
        matrix = sp.zeros(0, rank_torus)
    diagonal = smith_normal_form(matrix, domain=sp.ZZ)
    nonzero = [abs(int(diagonal[i, i]))
               for i in range(min(diagonal.shape)) if diagonal[i, i]]
    factors = tuple(d for d in nonzero if d > 1)
    torus_dimension = rank_torus - len(nonzero)
    finite = not stabilizer and torus_dimension == 0
    return {
        "weight_matrix": matrix,
        "effective_torus_rank": rank_torus,
        "unipotent_dimension": len(stabilizer),
        "torus_dimension": torus_dimension,
        "smith_factors": factors,
        "finite": finite,
        "geometric_order": prod(factors) if finite else None,
        "certifies_as": False,
    }


def parity_planes():
    """A length20 jet control, not an assertion of edge or AS realizability."""
    rng = random.Random(1927)
    planes = []
    for _ in range(3):
        b = sp.zeros(20, 4)
        b[0, 0] = 1
        for j in range(1, 4):
            b[j, j] = 1
            for d in range(j + 2, 20, 2):
                b[d, j] = rng.randrange(-2, 3)
        planes.append(b)
    return tuple(planes)


def cubic_rank(plane):
    m = plane.rows

    def multiply(a, b):
        return [sum(a[j] * b[d - j] for j in range(d + 1)) for d in range(m)]

    columns = []
    for i, j, k in combinations_with_replacement(range(4), 3):
        columns.append(sp.Matrix(multiply(multiply(plane[:, i], plane[:, j]), plane[:, k])))
    return sp.Matrix.hstack(*columns).rank()


def local_character_candidates():
    """All character multiplicities allowed by 1,t in U and Sym^3(U)=D.

    The theorem bounds the faithful tangent character order by19 before
    this finite search. No existence of an AS input is inferred.
    """
    result = {}
    triples = tuple(combinations_with_replacement(range(4), 3))
    assert len(triples) == 20
    for order in range(1, 20):
        target = Counter(d % order for d in range(20))
        pairs = []
        for a in range(order):
            for b in range(a, order):
                weights = (0, 1 % order, a, b)
                source = Counter(sum(weights[j] for j in indices) % order
                                 for indices in triples)
                if source == target:
                    pairs.append((a, b))
        if pairs:
            result[order] = tuple(pairs)
    return result


def main():
    from verify_finite_square_chart import frame
    from verify_curvilinear_window_orbits import jet_change

    x, y = frame()
    reduced = support_stabilizer((1,) * 20, (x, y, x))
    assert reduced["finite"] and reduced["geometric_order"] == 1
    assert reduced["effective_torus_rank"] == 57
    print("PASS: known symmetric AS twenty-point example, support kernel trivial", flush=True)

    planes = parity_planes()
    assert [cubic_rank(p) for p in planes] == [20, 20, 20]
    jet = support_stabilizer((20,), planes)
    assert jet["finite"] and jet["smith_factors"] == (2,)
    assert jet["unipotent_dimension"] == 0 and jet["geometric_order"] == 2
    signs = sp.diag(*[(-1) ** i for i in range(20)])
    for b in planes:
        assert signs * b == b * sp.diag(1, -1, 1, -1)
    print("PASS: exact length20 jet control, all cubic ranks20, support kernel mu2", flush=True)

    # Common nonlinear jet change, independent units and independent bases.
    moved = []
    for side, b in enumerate(planes):
        g = jet_change(20, [0, 1, 1], [1, side + 1])
        basis = sp.eye(4)
        basis[0, 2] = side + 1
        moved.append(g * b * basis)
    other = support_stabilizer((20,), moved)
    assert other["finite"] and other["smith_factors"] == (2,)
    print("PASS: nonlinear common jets and three independent unit/basis changes", flush=True)

    monomial = sp.eye(20)[:, :4]
    bad = support_stabilizer((20,), (monomial,) * 3)
    assert not bad["finite"] and bad["geometric_order"] is None
    assert bad["torus_dimension"] == 1
    assert not jet["certifies_as"] and not reduced["certifies_as"]
    print("PASS: positive-dimensional control rejected; no AS certification", flush=True)
    assert local_character_candidates() == {
        1: ((0, 0),), 2: ((0, 1),), 4: ((2, 3),),
        5: ((2, 3), (2, 4), (3, 4)), 7: ((2, 5), (3, 4)),
        8: ((2, 7),), 10: ((3, 4), (7, 8)),
    }
    print("PASS: all orders1..19 and all residual character pairs; allowed orders1,2,4,5,7,8,10", flush=True)


if __name__ == "__main__":
    main()
