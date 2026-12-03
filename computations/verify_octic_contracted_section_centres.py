"""Enumerate every projected symmetric quadratic matrix for one clustered quartet.

Work over Q. At a quadratic root, expand each field coefficient in the basis
1,t. The pair of rational matrices represents the same map by restriction of
scalars, so no approximate roots or chosen embeddings enter the tests.
"""
from itertools import combinations, combinations_with_replacement
from random import Random

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from verify_octic_adjoint_centre_test import monomials


def rational(matrix):
    return DomainMatrix.from_Matrix(matrix).convert_to(sp.QQ)


def plane_data():
    x, y = sp.symbols("x y")
    points = [(0, 0), (0, 1), (1, 1), (2, 1), (3, 1), (4, 3), (-1, 2)]
    def values(f, point):
        return f.subs({x: point[0], y: point[1]})
    def basis(degree, conditions):
        terms = [x**a*y**b for a, b in monomials(degree)]
        matrix = sp.Matrix([[values(f.diff(x, dx).diff(y, dy), p) for f in terms]
                            for p, dx, dy in conditions])
        return [sum(c*f for c, f in zip(v, terms)) for v in matrix.nullspace()]
    def conditions(points):
        return [(p, 0, 0) for p in points]
    ordinary = conditions(points) + [(points[0], 1, 0)]
    double = ordinary + [(p, i, 1-i) for p in points[-2:] for i in (0, 1)]
    full, singular = basis(4, ordinary), basis(4, double)
    assert (len(full), len(singular)) == (7, 3)
    rng = Random(14641)
    source = [sp.expand(sum(rng.randrange(1, 10)*f for f in system))
              for system in (singular, singular, full, full)]
    for p in points[-2:]:
        assert sp.Matrix([[values(f.diff(v), p) for v in (x, y)] for f in source[2:]]).det()
    old = basis(2, conditions([points[i] for i in (0, -2, -1)]))
    for f in basis(2, conditions(points[:1])):
        matrix = sp.Matrix([[sp.Poly(g, x, y).coeff_monomial(x**a*y**b)
                             for a, b in monomials(2)] for g in old + [f]])
        if matrix.rank() > len(old):
            old.append(f)
    assert len(old) == 5
    endpoints = [sp.Matrix([values(f, p) for f in old]) for p in points[-2:]]
    poly = lambda f: sp.Poly(f, x, y, domain=sp.QQ)
    return list(map(poly, source)), list(map(poly, old)), endpoints


def kernels(source, old):
    def coefficients(f, degree):
        terms = f.as_dict()
        return [terms.get(index, 0) for index in monomials(degree)]
    linear = sp.Matrix([coefficients(s*f, 6) for s in source for f in old])
    linear_kernel = rational(linear.T).nullspace().to_Matrix()
    pairs = list(combinations_with_replacement(range(5), 2))
    rows = []
    for a, b in combinations_with_replacement(source, 2):
        products = [coefficients(a*b*f, 10) for f in old]
        for i, j in pairs:
            blocks = [[0]*len(products[0]) for _ in old]
            blocks[i] = products[j]
            if i != j:
                blocks[j] = products[i]
            rows.append([value for block in blocks for value in block])
    symmetric_kernel = rational(sp.Matrix(rows).T).nullspace().to_Matrix()
    assert (linear_kernel.rows, symmetric_kernel.rows) == (2, 4)
    return linear_kernel, symmetric_kernel, pairs


def field_matrix(constant, linear, modulus):
    # Multiplication by A + t B where t² = -l t - m.
    l, m = modulus.nth(1), modulus.nth(0)
    return constant.row_join(-m*linear).col_join(linear.row_join(constant-l*linear))


def quartic_minor_rank(matrix0, matrix1, pairs, modulus):
    quadratics = list(combinations_with_replacement(range(4), 2))
    quartics = list(combinations_with_replacement(range(4), 4))
    index = {word: i for i, word in enumerate(quartics)}
    table = [[index[tuple(sorted(a+b))] for b in quadratics] for a in quadratics]
    def product(a, b):
        result = [0]*len(quartics)
        for i, u in enumerate(a):
            for j, v in enumerate(b):
                result[table[i][j]] += u*v
        return sp.Matrix([result])
    l, m = modulus.nth(1), modulus.nth(0)
    def entry_product(ij, kl):
        i, j = pairs.index(tuple(sorted(ij))), pairs.index(tuple(sorted(kl)))
        cross = product(matrix1.row(i), matrix1.row(j))
        return (product(matrix0.row(i), matrix0.row(j))-m*cross,
                product(matrix0.row(i), matrix1.row(j))+product(matrix1.row(i), matrix0.row(j))-l*cross)
    rows0, rows1 = [], []
    for (a, b), (c, d) in combinations_with_replacement(combinations(range(5), 2), 2):
        left = entry_product((a, c), (b, d))
        right = entry_product((a, d), (b, c))
        rows0.append(left[0]-right[0])
        rows1.append(left[1]-right[1])
    expanded = field_matrix(sp.Matrix.vstack(*rows0), sp.Matrix.vstack(*rows1), modulus)
    return rational(expanded).rank() // 2


def main():
    source, old, endpoints = plane_data()
    linear, symmetric, pairs = kernels(source, old)
    t = sp.symbols("t")
    centre = endpoints[0] + t*endpoints[1]
    first = sp.Matrix(2, 4, lambda i, j: (linear[i, 5*j:5*j+5]*centre)[0])
    assert first[:, 2:] == sp.zeros(2)
    trivial = sp.Poly(first[:, :2].det(), t).monic()
    def evaluate(z):
        return sp.Matrix(50, 4, lambda n, k: sum(
            symmetric[k, 15*(n//5)+pairs.index(tuple(sorted((n%5, j))))]*z[j]
            for j in range(5)))
    P, Q = map(evaluate, endpoints)
    assert rational(Q).rank() == 4
    pivots = list(rational((P+4*Q).T).rref()[1])
    ring = sp.QQ.poly_ring(t)
    pencil = DomainMatrix.from_Matrix(P[pivots, :]+t*Q[pivots, :]).convert_to(ring)
    determinant = sp.Poly(ring.to_sympy(pencil.det()), t).monic()
    assert determinant.degree() == 4 and determinant.is_sqf
    residual = determinant.exquo(trivial)
    assert residual.is_irreducible and trivial.is_irreducible
    for g, expected in [(trivial, 0), (residual, 20)]:
        kernel = rational(field_matrix(P, Q, g)).nullspace().to_Matrix()
        assert kernel.rows == 2
        vec = kernel.row(0)
        vec /= next(c for c in vec if c != 0)
        coeffs = [vec[:, 0:4]*symmetric, vec[:, 4:8]*symmetric]
        matrices = [sp.Matrix(15, 10, lambda i, j: v[15*j+i]) for v in coeffs]
        assert quartic_minor_rank(*matrices, pairs, g) == expected
    print("PASS over Q: two moving linear relations, four symmetric complete-coordinate relations; "
          "four simple geometric centres, two identically rank-one, two with 20 independent quartic minors.")


if __name__ == "__main__":
    main()
