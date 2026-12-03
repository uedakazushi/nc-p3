"""Exact local control for the neighboring tangent-plane cuts, over QQ."""
from itertools import combinations_with_replacement, product

from sympy import Matrix, Poly, QQ, groebner, symbols


u, v = symbols("u v")
n = u**2 + v**2
m = 3*u**2 + v**2
edge = [u*m-u*n, v*m-2*v*n]
assert [f.expand() for f in edge] == [2*u**3, u**2*v - v**3]


def standard_basis(generators):
    basis = groebner(generators, u, v, order="grlex", domain=QQ)
    assert basis.is_zero_dimensional
    initial = [f.LM(order=basis.order).exponents for f in basis.polys]
    top_u = min(i for i, j in initial if not j)
    top_v = min(j for i, j in initial if not i)
    return {(i, j) for i, j in product(range(top_u), range(top_v))
            if not any(i >= a and j >= b for a, b in initial)}


n_direction = [f.expand() for f in edge + [u*n, v*n]]
m_direction = [f.expand() for f in edge + [u*m, v*m]]
jet = {(i, j) for i in range(3) for j in range(3-i)}
assert standard_basis(n_direction) == standard_basis(m_direction) == jet
for direction in (n_direction, m_direction):
    basis = groebner(direction, u, v, domain=QQ)
    for triple in combinations_with_replacement((u,v), 3):
        assert not basis.reduce(triple[0]*triple[1]*triple[2])[1]
quad = [u**2, u*v, v**2]
assert Matrix([[Poly(f,u,v).coeff_monomial(t) for t in quad] for f in (n,m)]).rank() == 2
assert [len(standard_basis(fs)) for fs in (edge, n_direction, edge+[n], edge+[m], [n,m])] == [9, 6, 5, 5, 4]
print("PASS: lengths 9/6/5/4 and independent normal socle lines over QQ")
