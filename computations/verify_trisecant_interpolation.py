"""Exact binary restrictions and all eight idempotent weight fibres over Q."""
from itertools import product
from sympy import Matrix, eye, expand, groebner, symbols

t, u, x, y, z = symbols("t u x y z")
points = ((1, 0), (0, 1), (-1, -1))
forms = (t*(t-u)*(t-x*u), u*(u-t)*(u-y*t), -t*u*(z*t+(1-z)*u))
G = Matrix([[0, y, z], [x, 0, 1-z], [1-x, 1-y, 0]])
for i, (a, b) in enumerate(points):
    for j, f in enumerate(forms):
        assert f.subs({t: a, u: b}) == int(i == j)
        c, d = points[j]
        value = (c*f.diff(t)+d*f.diff(u)).subs({t: a, u: b})
        assert expand(value-3*int(i == j)-G[i, j]) == 0
assert (eye(3)-G).det().expand() == 0
weights = (x*y, (1-x)*z, (1-y)*(1-z))
s = symbols('s')
assert expand(G.charpoly(s).as_expr() - (s-1)*(s**2+s+1-sum(weights))) == 0
for bits in product((0, 1), repeat=3):
    relations = [a-b for a, b in zip(weights, bits)]
    basis = groebner(relations, x, y, z, domain='QQ')
    if sum(bits) == 2:
        expected = [1]
    elif sum(bits) == 0:
        expected = [x*(x-1), x-z, x+y-1]
    elif sum(bits) == 3:
        expected = [x*y-1, (1-x)*z-1]
        for i, j in product(range(3), repeat=2):
            assert basis.reduce((eye(3)-G).minor_submatrix(i, j).det())[1] == 0
    else:
        expected = {(1, 0, 0): [x-1, y-1], (0, 1, 0): [x, z-1], (0, 0, 1): [y, z]}[bits]
    assert basis == groebner(expected, x, y, z, domain='QQ')
    print(bits, basis.polys)
print('PASS: all normalized cubic restrictions and binary weight fibres.')
