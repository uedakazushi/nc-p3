"""Reduced reflection pencils: finite counts and the nodal completed equations."""
from collections import Counter
from itertools import combinations, product
import sympy as sp


def shifts(size):
    # (sign, coefficient of r modulo 8, independent 2-torsion)
    group = list(product([1, -1], range(8), range(size)))

    def mul(x, y):
        e, a, b = x
        s, c, d = y
        return e*s, (a+e*c) % 8, (b+d) % size

    def inv(x):
        e, a, b = x
        return e, -e*a % 8, b

    stabilizer = {x for x in group if x[0] == (-1)**x[1]}
    exchange = set(group)-stabilizer
    assert len(stabilizer) == len(exchange) == 8*size
    orbits = {frozenset(mul(mul(h, x), inv(h)) for h in stabilizer)
              for x in exchange}
    assert set().union(*orbits) == exchange
    results = Counter()
    for orbit in orbits:
        kinds = {'balanced' if e == 1 else ('-I' if b else 'I') for e, a, b in orbit}
        assert len(kinds) == 1
        results[kinds.pop()] += 1
    assert results == Counter({'I': 1, '-I': size-1, 'balanced': 2*size})
    print('orbits', size, results)


def divisions():
    two = list(combinations(range(4), 2))
    choices = {(a, b) for a, b in product(two, two) if (sum(a)+sum(b)) % 4 == 1}
    assert len(choices) == 8
    assert choices == {(tuple(sorted((x+d) % 4 for x in a)),
                        tuple(sorted((x-d) % 4 for x in b)))
                       for a, b in [((0, 1), (1, 3)), ((1, 3), (0, 1))]
                       for d in range(4)}
    for h in range(4):
        limits = Counter()
        for a, b in choices:
            # 2p=ht, so -p+jt=p+(j-h)t.
            limits[tuple(int(j in a)+int((j+h) % 4 in b) for j in range(4))] += 1
        expected = {v for v in product(range(3), repeat=4)
                    if sum(v) == 4 and (2*h+sum(j*n for j, n in enumerate(v))) % 4 == 1}
        assert set(limits) == expected and len(expected) == 4
        assert all(sorted(v) == [0, 1, 1, 2] and limits[v] == 2 for v in expected)
    print('eight partitions and all ramification profiles')


def node():
    z, c, a, b, d, e, f, g, h = sp.symbols("z c a b d e f g h")
    i = sp.I
    x = c*(z**4+i)+a*z**3+b*z*z+d*z
    y = e*(z**4-i)+f*z**3+g*z*z+h*z
    eqs = sp.Matrix([sp.expand(x*y).coeff(z, j) for j in (6, 2, 5, 3, 7, 1)])
    variables = [c, a, b, d, e, f, g, h]
    for pair in [(d, f), (a, h)]:
        jac = eqs.jacobian(variables).subs({v: int(v in pair) for v in variables})
        assert jac.rank() == 6
    eqs = eqs.subs({b: 1, g: 1})
    assert eqs.jacobian([c, e, f, h, a, d]).subs({v: 0 for v in variables}).rank() == 4
    sub = {c: (a*a-i*d*d)/2, e: (a*a+i*d*d)/2, f: -a, h: -d}
    polys = [sp.Poly(v.expand(), a, d, extension=i) for v in eqs.subs(sub)]
    for v in polys[:4]:
        assert v.is_zero or all(sum(power) >= 3 for power in v.monoms())
    assert polys[4].as_expr() == i*a*d**2
    assert polys[5].as_expr() == -i*a**2*d
    print('two simple nodal splits and the embedded point initial cubics')


def polygons():
    a, b, c, d = roots = sp.symbols("a b c d")
    e1, e2, e3, e4 = [sp.symmetric_poly(k, *roots) for k in range(1, 5)]
    two = (a*c+b*d)*(a*d+b*c)
    assert sp.expand(two-c*d*(a+b)**2-a*b*(c+d)**2+4*a*b*c*d) == 0
    assert sp.expand((a*b+c*d)*two-e1**2*e4+4*e2*e4-e3**2) == 0
    parts = {v for v in combinations(range(6), 3) if sum(v) % 3 == 1}
    assert len(parts) == 6
    seed = min(parts)
    assert {tuple(sorted((x+j) % 6 for x in seed)) for j in range(6)} == parts
    A, B = sp.symbols('A B')
    for l in [(1+t*sp.sqrt(-3))/2 for t in (-1, 1)]:
        m = 1-l
        r = -1/(l*(l-m))
        D = (2*A*B-A**3)/(l-m)
        assert sp.simplify(-A*D+B*(A*A-B)+(B-l*A*A)*(B-r*A*A)) == 0
        assert sp.simplify(D.subs(B, l*A*A)-A**3) == 0
        assert sp.simplify(2*r-1) != 0
        z = sp.Symbol('z')
        eq = sp.Poly(sp.expand((z**3+A*z*z+B*z+l*D)*
                               (z**3-A*z*z+(A*A-B)*z-m*D)-z**6+D**2), z)
        assert sp.simplify(eq.as_expr()-(-A*D+B*(A*A-B))*z**2-(l*A*A-B)*D*z) == 0
    print('polygon quartics and both ends of the order-three pencil')


if __name__ == '__main__':
    divisions()
    shifts(1)
    shifts(2)
    node()
    polygons()
