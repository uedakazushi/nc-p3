"""Rational rank witnesses for free variables on the last arrow."""

from itertools import combinations, combinations_with_replacement
from math import comb

import sympy as sp

from finite_rank_recognition import I, Paths, five_center_bound, sparse
from verify_trisecant_middle_simple_obstruction import (
    common_quadric_data,
    last_arrow_equations,
    null_columns,
)


def main():
    tensor, t, forms = common_quadric_data()
    # For v=(1,0), T^*ev_v has nonsingular middle catalecticant.
    assert sp.Matrix(3, 3, lambda i, j: t[0, i + j]).det()
    system = last_arrow_equations(t, forms)
    assert system.shape == (42, 36)
    basis = null_columns(system)
    assert basis.shape == (36, 4)

    # Five columns restricted to any three-dimensional solution subspace
    # are independent: every nonzero combination has rank at least two.
    m = [sp.Matrix(3, 12, lambda i, u: basis[4 * (3 * i + u % 3) + u // 3, a]) for a in range(4)]
    cols = list(sp.Matrix.vstack(*m).rref()[1])
    assert len(cols) == 5
    a = sp.Matrix.vstack(*m)[:, cols]
    rows = []
    for i, j in combinations_with_replacement(range(5), 2):
        b = (a[:, i] + a[:, j]).reshape(4, 3)
        rows.append([b[r, c].det() for r in combinations(I, 2) for c in combinations(range(3), 2)])
    assert sp.Matrix(rows).to_DM().rank() == 15
    print("QQ: catalecticant 3, equation rank 32, fifteen independent quadrics", flush=True)

    edges = []
    for _ in I:
        edges.append([sparse(c) for c in tensor.columnspace()])
        entries = list(tensor)
        tensor = sp.Matrix(16, 16, [entries[64 * (i % 4) + i // 4] for i in range(256)])
    paths = Paths(edges)
    assert all(paths.check(n, comb(n + 3, 3)) for n in range(1, 6))
    centers = paths.center()
    assert centers is not None
    expected = [1, 4, 10, 20, 31, 40, 44, 40, 31]
    assert not five_center_bound(edges, centers, expected)
    print("QQ: five centers, full cut exceeds four-parameter bound by length eight")


if __name__ == "__main__":
    main()
