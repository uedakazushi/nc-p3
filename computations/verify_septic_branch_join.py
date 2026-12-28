"""A rational model for the generators in septic_branch_join.tex.

On the Segre quadric use coordinates b_ij = u_i v_j. The second quadric
is u0^2(v0^2+v1^2)+u1^2(v0^2+2 v1^2); the two quadratic maps have
disjoint branch values. On it write u0^2 = theta (v0^2+2 v1^2) and
u1^2 = -theta (v0^2+v1^2). Thus O(2,0) = O(0,2) on the curve, and
m = (u0^2,u1^2,u0 u1,theta v0 v1) gives the other quartic system.
The symmetric matrix below represents m m^t / theta.
"""
from collections import Counter
from itertools import combinations, product

from sympy import Matrix, QQ, groebner, symbols


a = symbols("a0:4")
b = symbols("b0:4")
z = symbols("z")


def model():
    x, y, u, v = b
    quadrics = (x * v - y * u, x**2 + y**2 + u**2 + 2 * v**2)
    matrix = Matrix([
        [x**2 + 2*y**2, -x**2 - y**2, x*u + 2*y*v, x*y],
        [-x**2 - y**2, -u**2 - v**2, -x*u - y*v, u*v],
        [x*u + 2*y*v, -x*u - y*v, -x**2 - y**2, x*v],
        [x*y, u*v, x*v, x**2 + u**2],
    ])
    return quadrics, matrix


def rank_and_square():
    quadrics, matrix = model()
    pencil = groebner(quadrics, *b, domain=QQ, order="grevlex")
    pairs = list(combinations(range(4), 2))
    for rows, cols in product(pairs, repeat=2):
        minor = matrix.extract(rows, cols).det()
        assert pencil.reduce(minor)[1] == 0
    # The entries span the eight-dimensional degree-two quotient.
    entries = [pencil.reduce(f)[1] for f in matrix]
    coefficients = Matrix([[f.expand().coeff(x*y) for x, y in combinations(b, 2)]
                           + [f.expand().coeff(x, 2) for x in b] for f in entries])
    assert coefficients.rank() == 8
    cubics = matrix * Matrix(a)
    quartic = (Matrix(a).T * cubics)[0].expand()
    for f in cubics * cubics.T - quartic * matrix:
        relation = groebner_reduce_coefficients(pencil, f)
        assert not relation
    return len(pairs)**2, len(cubics), quartic.as_poly(*a, *b).total_degree()


def groebner_reduce_coefficients(pencil, f):
    return any(pencil.reduce(c)[1] != 0 for c in f.expand().as_poly(*a).coeffs())


def numerator():
    quadrics, matrix = model()
    relations = list(quadrics) + list(matrix * Matrix(a))
    ring = groebner(relations, *a, *b, domain=QQ, order="grevlex")
    # Inclusion-exclusion on the initial monomials, combining equal lcm's.
    coefficients = Counter({(0,) * 8: 1})
    for g in ring.polys:
        lead = g.LM(order=ring.order).exponents
        for monomial, n in list(coefficients.items()):
            if n:
                lcm = tuple(max(i, j) for i, j in zip(monomial, lead))
                coefficients[lcm] -= n
    return sum(n * z**sum(m) for m, n in coefficients.items()).expand()


if __name__ == "__main__":
    print("minors, cubics, double-divisor degree", rank_and_square())
    p = numerator()
    print("numerator over the polynomial ring", p)
    assert p == 1 - 2*z**2 - 4*z**3 + 9*z**4 - 4*z**5
    assert p == ((1-z)**3 * (1 + 3*z + 4*z**2)).expand()
