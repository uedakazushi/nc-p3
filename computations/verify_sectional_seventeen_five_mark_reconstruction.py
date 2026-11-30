"""Recover one marked rational plane sextic over Q and check its five double fibres."""

from functools import reduce
from sympy import Matrix, Poly, gcd, symbols

t = symbols("t")
pairs = [(0, 3), (-1, 5), (1, 8), (-2, 6), (2, 9)]
images = [(1, 2), (3, 1), (0, 4), (2, -1), (5, 3)]
rows = []
for (first, second), (x, y) in zip(pairs, images):
    for point in (first, second):
        values = [point**i for i in range(7)]
        rows.extend([[-x*a for a in values] + values + [0]*7,
                     [-y*a for a in values] + [0]*7 + values])
solutions = Matrix(rows).nullspace()
assert len(solutions) == 1
coef = solutions[0]
forms = [Poly(sum(coef[7*j+i]*t**i for i in range(7)), t) for j in range(3)]
assert max(f.degree() for f in forms) == 6 and reduce(gcd, forms).degree() == 0
for (u, v), (x, y) in zip(pairs, images):
    fibre = gcd(forms[1]-x*forms[0], forms[2]-y*forms[0]).monic()
    assert fibre == Poly((t-u)*(t-v), t, domain=fibre.domain)
    assert any(f.nth(6)-a*forms[0].nth(6) for f, a in zip(forms[1:], (x, y)))
products = [Poly(t**i * f.as_expr(), t) for f in forms for i in range(3)]
assert Matrix([[f.nth(k) for f in products] for k in range(9)]).rank() == 9
print("Verified the 20-by-21 reconstruction, five prescribed fibres and degree-two syzygy bound")
