"""The transcendental form, the square-period lattice and two fibers."""
from itertools import product

from sympy import Matrix, diag, gcdex
from sympy.matrices.normalforms import hermite_normal_form as hnf


GRAM = Matrix([[0, 0, -1], [0, 2, 0], [-1, 0, 0]])


def kernel(row):
    """Unimodular column reduction of a three-entry primitive covector."""
    u = diag(1, 1, 1)
    v = Matrix([row])
    for i in (1, 2):
        a, b = (v*u)[0], (v*u)[i]
        if a == b == 0:
            continue
        s, t, g = gcdex(a, b)
        op = diag(1, 1, 1)
        op[0, 0], op[i, 0] = s, t
        op[0, i], op[i, i] = -b/g, a/g
        u = u*op
    assert abs(u.det()) == 1 and v*u == Matrix([[1, 0, 0]])
    return u[:, 1:]


def lattices(a, b, c):
    m = kernel([c, b, a])
    cols = [2*m[:, 0], 2*m[:, 1]]
    for i, j in product(range(2), repeat=2):
        v = m*Matrix([i, j])
        if v[0] % 2 == v[2] % 2 == 0:
            cols.append(v)
    n = hnf(Matrix.hstack(*cols))
    return m.T*GRAM*m, n.T*GRAM*n


def quotient_lines(a, b, c):
    return [(r, s) for r, s in product(range(2), repeat=2)
            if (c*r*r + b*r*s + a*s*s) % 2]


def examples(m):
    """Columns are written relative to (1,sqrt(-m))."""
    k = 1 if m == 5 else 0
    # For I=(2,k+r) compute I^2/2 and P(I)/2.
    p = Matrix([[2, k, (k*k-m)//2], [0, 1, k]])
    return hnf(p), hnf(p*diag(1, 2, 1))


if __name__ == "__main__":
    for form in [(1, 1, 1), (1, 0, 1), (2, 1, 2), (2, 2, 3), (2, 0, 3)]:
        print(form, "T, T(Y)", *lattices(*form))
    for m in (5, 6):
        print(m, "ordinary and square spans", *examples(m))
