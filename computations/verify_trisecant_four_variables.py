"""Rational rank witnesses for the last arrow and the paths y,G,x."""
from itertools import product

import sympy as sp

from verify_trisecant_middle_simple_obstruction import (
    common_quadric_data,
    last_arrow_equations,
    null_columns,
)


def main():
    _, t, forms = common_quadric_data()
    # Two nine-spaces meet in dimension four, so the common quadric
    # is unique. These are the two catalecticant (Hankel) spaces.
    hankel = [sp.Matrix(5, 5, lambda i, j: int(i+j == d)) for d in range(9)]
    both = hankel + [t.T*h*t for h in hankel]
    assert t.det() and sp.Matrix.hstack(*(h.reshape(25, 1) for h in both)).to_DM().rank() == 14
    assert sp.Matrix.hstack(*(h.reshape(25, 1) for h in forms)).to_DM().rank() == 4
    s = last_arrow_equations(t, forms)
    basis = null_columns(s)
    assert s.shape == (42, 36) and s.to_DM().rank() == 32
    assert basis.shape == (36, 4) and basis.to_DM().rank() == 4
    assert (s*basis).is_zero_matrix
    x = [sp.Matrix(2, 3, lambda i, j: int(l == j+1) if i == 0 else -int(l == j))
         for l in range(4)]
    g = [[sp.Matrix(3, 3, lambda i, j: basis[4*(3*i+j)+l, r]) for r in range(4)]
         for l in range(4)]
    rows = [list(sp.Matrix.hstack(*(v*m*u.T for m in gs))) for u, gs, v in product(x, g, x)]
    matrix = sp.Matrix(rows)
    assert matrix.shape == (64, 16) and matrix.to_DM().rank() == 16
    print('QQ: Hankel sum 14, last arrow rank 32, kernel 4, triple span 16')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    main()
