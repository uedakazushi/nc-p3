"""Check the quotient determinant and a transverse derivative over QQ."""
from itertools import combinations, combinations_with_replacement, product
import sympy as sp

from verify_finite_rank_recognition import nodal

indices = range(4)
upper = list(combinations(range(10), 2))
cols = list(product(combinations_with_replacement(indices, 2), combinations(indices, 2)))


def flatten(form):
    return sp.Matrix([form[4*i+j, 4*k+l] for (i, k), (j, l) in cols])


def restriction(k, h):
    rows = []
    for (i, m), (j, n) in cols:
        e = sp.zeros(4)
        e[i, m] = e[m, i] = 1
        f = sp.zeros(4)
        f[j, n], f[n, j] = 1, -1
        matrix = k.T*sp.kronecker_product(e, f)*h
        rows.append([matrix[r, s] for r, s in upper])
    return sp.Matrix(rows).T


def test(c):
    w = nodal(c)
    frame = []
    for i, j in product(indices, repeat=2):
        if (i, j) == (3, 3):
            continue
        e = sp.zeros(4)
        e[i, j] = 1
        if i == j:
            e[3, 3] = -1
        m = sp.kronecker_product(sp.eye(4), e)
        frame.append(flatten(m*w-w*m.T))
    frame = sp.Matrix.hstack(*frame)
    pivots = frame.T.rref()[1]
    assert len(pivots) == 15
    complement = [i for i in range(60) if i not in pivots]
    k = sp.Matrix.hstack(*w.nullspace())
    r = restriction(k, k)
    assert (r*frame).is_zero_matrix
    square = r[:, complement]
    if c != -2:
        assert square.to_DM().rank() == 45
        return
    # Columns of R(c) are affine linear in the moving gluing parameter.
    x = sp.Symbol("x")
    def sections(t):
        return (1+t*x**4, x, x**2, x**3)
    def plane(t):
        m = sp.Matrix([[sp.expand(u*v).coeff(x, j) for j in range(8)]
                       for u, v in product(sections(2), sections(t))])
        pencil = sp.Matrix([[2,3,4,5,3,2,1,2],[5,7,1,2,4,5,2,3]])
        return m*sp.Matrix.hstack(*pencil.nullspace())
    p = plane(c).T
    assert p.rank() == 6 and (p*k).is_zero_matrix
    dp = plane(c+1).T-p
    basis = p.rref()[1]
    dk = -sp.eye(16)[:, basis]*p[:, basis].inv()*dp*k
    assert (dp*k+p*dk).is_zero_matrix
    derivative = (restriction(dk, k)+restriction(k, dk))[:, complement]
    left, = square.T.nullspace()
    right, = square.nullspace()
    assert (left.T*derivative*right)[0] != 0


if __name__ == "__main__":
    test(3)
    test(-2)
    print("PASS: 15 frame directions, ranks 45 and 44, simple zero")
