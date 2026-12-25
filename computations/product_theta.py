"""Alternation for the pencil on a smooth plane quintic and its transpose."""
from itertools import combinations, combinations_with_replacement

import sympy as sp

from product_dynamics import FIRST, SECOND, U, quintic

PAIRS = tuple(combinations_with_replacement(range(3), 2))


def presentation(first=FIRST, second=SECOND):
    rows = [list(U)+[0, 0], [0]+list(U)+[0], [0, 0]+list(U)]
    return sp.Matrix(rows+[list(m.T*sp.Matrix(U)) for m in (first, second)])


def alternate(m):
    """Columns indexed by (i,j) in Hom(U,S*), with row-major convention."""
    if m.shape != (5, 5) or m != sum((x*m.diff(x) for x in U), sp.zeros(5)):
        raise ValueError("expected a five by five matrix of linear forms")
    x = sp.Matrix(5, 3, sp.symbols("t:15"))
    slices = [m.diff(u).T for u in U]
    differences = [slices[i]*x.col(j)-slices[j]*x.col(i)
                   for i, j in combinations(range(3), 2)]
    return sp.Matrix.vstack(*differences).jacobian(x.reshape(15, 1))


def quadratic_form(vector):
    # uv maps to the action m(u)^t psi(v); a cross term occurs once.
    q = sp.zeros(3)
    for (i, j), a in zip(PAIRS, vector, strict=True):
        q[i, j] += a
        q[j, i] += a
    return q


def recover(m):
    ker = alternate(m).nullspace()
    if len(ker) != 1:
        raise ValueError("expected a unique projective symmetrizer")
    psi = ker[0].reshape(5, 3)
    n = sp.Matrix.hstack(*(m.diff(U[i]).T*psi.col(j) for i, j in PAIRS))
    if n.rank() != 5 or psi.rank() != 3:
        raise ValueError("rank loss")
    q = quadratic_form(n.nullspace()[0])
    if not q.det():
        raise ValueError("singular conic")
    pencil = sp.Matrix.hstack(*psi.T.nullspace())
    return psi, q, pencil


def tangent_cup(q):
    """Bilinear form on Sym^2 U, evaluated on a basis of pure squares."""
    eye = sp.eye(3)
    vectors = [eye.col(i)+eye.col(j) for i, j in PAIRS]
    return sp.Matrix([[(u.cross(v).T*q*u.cross(v))[0] for v in vectors]
                      for u in vectors])


if __name__ == "__main__":
    m = presentation()
    if sp.expand(m.det(method="domain-ge")-quintic().as_expr()) != 0:
        raise ArithmeticError("wrong quintic")
    for matrix in (m, m.T):
        psi, q, pencil = recover(matrix)
        print("rank, conic determinant, pencil dimension",
              alternate(matrix).rank(), q.det(), pencil.rank())
    q = sp.diag(*U)
    print("cup determinant ratio", sp.cancel(tangent_cup(q).det()/q.det()**2))
