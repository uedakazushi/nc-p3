"""Exact extension bounds for a plane of rank two. Run with Python 3 and SymPy."""
from itertools import combinations, combinations_with_replacement, product
from sympy import Matrix, Poly, ZZ, symbols, zeros


x = symbols("s t r")
u, v = Matrix([*x, 0]), Matrix([0, *x])
base = u * v.T + v * u.T
pairs = list(combinations(range(4), 2))
slots = list(combinations_with_replacement(pairs, 2))


def minors(m):
    return Matrix([m[i,k]*m[j,l] - m[i,l]*m[j,k] for (i,j),(k,l) in slots])


def coefficients(forms, degree):
    exps = [a for a in product(range(degree+1), repeat=3) if sum(a) == degree]
    rows = []
    for f in forms:
        p = Poly(f, *x, domain=ZZ)
        assert all(sum(e) == degree for e in p.as_dict())
        rows.append([p.coeff_monomial(a) for a in exps])
    return Matrix(rows)


def extension_matrix(relations, degree):
    columns = []
    for i, j in combinations_with_replacement(range(4), 2):
        for mon in (x if degree else (1,)):
            a = zeros(4)
            a[i,j] = a[j,i] = mon
            polar = minors(base+a) - minors(base) - minors(a)
            c = coefficients(relations * polar, degree+2)
            columns.append(c.reshape(c.rows*c.cols, 1))
    return Matrix.hstack(*columns)


if __name__ == "__main__":
    b = coefficients(minors(base), 4)
    c = Matrix.hstack(*b.T.nullspace()).T
    assert b.shape == (21, 15) and b.rank() == 15 and c.shape == (6, 21)
    assert c.rank() == 6 and c*b == zeros(6, 15)
    for degree, shape, rank in [(1, (60, 30), 20), (0, (36, 10), 10)]:
        d = extension_matrix(c, degree)
        assert d.shape == shape and d.rank() == rank
        rows = list(d.T.rref()[1])
        cols = list(d.rref()[1])
        det = d.extract(rows, cols).det()
        assert det != 0
        print("degree", degree, "shape", shape, "rank", rank, "pivot determinant", det)
