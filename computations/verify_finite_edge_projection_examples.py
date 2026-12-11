"""Exact relative tangent/flip dimensions for two previously certified finite edges.

The finite-edge and AS-extension certificates remain in the source papers and
original scripts. This script checks only the two directed linear maps over Q;
it makes no inference about all edges or positive-dimensional root fibers.
"""

import sympy as sp

from verify_finite_square_tangent_instantons import edge, tangent_and_flip


def elliptic_edge():
    x = sp.eye(4).col_join(sp.Matrix([
        [1, 6, -8, -14], [-5, -2, -14, -4],
        [-3, 9, -15, -3], [1, -11, -15, 10],
    ]))
    y = sp.Matrix.hstack(*x.T.nullspace())
    mixed = sp.Matrix.hstack(*(
        x[:, i].multiply_elementwise(y[:, j])
        for i in range(4) for j in range(4)
    ))
    weights = (1, 2, 3, 4, 5, 6, 7, -28)
    gram = mixed.T * sp.diag(*(sp.Rational(1, a) for a in weights)) * mixed
    relation = sp.Matrix.hstack(*gram.columnspace())
    assert relation.shape == (16, 6)
    return relation


def directed_dimensions(relation):
    reverse = relation[[4 * (i % 4) + i // 4 for i in range(16)], :]
    return tangent_and_flip(relation), tangent_and_flip(reverse)


def main():
    values = {
        'charge_four_instanton': directed_dimensions(edge()),
        'rank_eight_elliptic': directed_dimensions(elliptic_edge()),
    }
    assert values == {
        'charge_four_instanton': ((1, 4), (0, 0)),
        'rank_eight_elliptic': ((0, 4), (0, 4)),
    }
    for name, pair in values.items():
        print(name, 'directed (root tangent, flip intersection):', pair)
    print('PASS over Q. No uniform fiber-finiteness or AS conclusion is inferred.')


if __name__ == '__main__':
    main()
