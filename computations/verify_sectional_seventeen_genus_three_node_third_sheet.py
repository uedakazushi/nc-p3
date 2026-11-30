"""Check the simple-root interpolation and allowable conductor root multiplicities."""

from itertools import product

import sympy as sp


def verify():
    u, v, x, y = sp.symbols('u v x y')
    adj_rank_one = sp.Matrix([u, v])*sp.Matrix([[u, v]])
    vector = sp.Matrix([x, y])
    assert sp.expand((vector.T*adj_rank_one*vector)[0] - (u*x+v*y)**2) == 0
    assert adj_rank_one*vector == sp.Matrix([u**2*x+u*v*y, u*v*x+v**2*y])
    roots = (0, 1, 2, 3)
    assert sp.Matrix([[r**j for j in range(4)] for r in roots]).det() != 0
    repeated = {tuple(sorted(row)) for s in (2, 3) for row in product(range(1, 5), repeat=s)
                if 1+sum(row) == 4 and max(row) > 1}
    assert repeated == {(1, 2)}
    print('PASS: rank-one square, cubic interpolation and conductor root profile')


if __name__ == '__main__':
    verify()
