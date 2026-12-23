"""Exact identities for all parameters of the cyclic-five quadratic CI."""
import argparse
from collections import Counter
from itertools import combinations, combinations_with_replacement

import sympy as sp

from verify_cyclic_five_double_point_as import relations
from verify_edge_transport import single_site


def five_points():
    """Projective pair invariant on two pentagons, in Q(r)[z]/Phi_5."""
    r, z = sp.symbols('r z')
    field = sp.QQ.frac_field(r)
    cycl = sp.Poly(sp.cyclotomic_poly(5, z), z, domain=field)
    weights, powers = (0, 2, 4, 1), (0, 1, 1, 0)
    pairs = [[(i, j, powers[i]+powers[j]) for i, j in combinations_with_replacement(range(4), 2)
              if (weights[i]+weights[j]) % 5 == d] for d in range(5)]
    assert all(len(pair) == 2 and pair[0][2] != pair[1][2] for pair in pairs)

    def reduce(x):
        return sp.Poly(sp.cancel(x), z, domain=field).rem(cycl).as_expr()

    def polar(x, y, t):
        # Interpolate the quadric for (x,1) and evaluate its polar at (x,1),(y,t).
        def ev(p):
            i, j, _ = p
            return (t**weights[i]*y**powers[i]*x**powers[j]
                    + t**weights[j]*x**powers[i]*y**powers[j])

        alt = r if x == 1 else 1
        total = 0
        for p, q in pairs:
            det = x**p[2]*alt**q[2]-x**q[2]*alt**p[2]
            total += sp.cancel((alt**q[2]*ev(p)-alt**p[2]*ev(q))/det)
        return reduce(total/10)

    def product(x, y, e):
        return reduce(polar(x, y, z**e)*polar(y, x, z**((-e) % 5)))

    a, b = product(1, 1, 1), product(1, 1, 2)
    c, d = product(1, r, 1), product(1, r, 0)
    assert not reduce(product(r, r, 1)-b) and not reduce(product(r, r, 2)-a)
    assert not reduce(product(1, r, 2)-c)
    u = r+1/r
    assert not reduce((a-b)**2-(3*u+4)**2/(80*(u**2-4)))
    assert not reduce(a+b-c-d+3*(u-7)*(u+3)**2/(100*(u**2-4)))
    assert not reduce(d-(u+3)**2/(25*(u+2)))
    assert not reduce(c+(u**3-16*u**2+27*u+127)/(100*(u**2-4)))
    assert not reduce(product(1, 1, 0)-1)
    print('All four edge colors on the ten rank-two forms, over Q(r,zeta_5)')


def extra():
    """The nonmonomial matrix at -16/9 anticommutes with the half turn."""
    v, t = sp.symbols('v t')
    field = sp.groebner([v*v+v-1, 9*t**4+1], t, v, domain=sp.QQ)

    def reduce(x):
        return field.reduce(sp.expand(x))[1]

    def apply(m):
        return m.applyfunc(reduce)

    a = (1, -3*t**3*(v+2), 3*t**2*(v+1), t*v)
    g = sp.Matrix(4, 4, lambda i, j: reduce((3*t**2)**j*a[(i+j) % 4]))
    p = sp.eye(4)[:, [1, 2, 3, 0]]
    assert apply(g*g) == sp.eye(4)*(5*v/3+5)
    assert apply(g*p-3*t**2*p.T*g) == sp.zeros(4)
    assert g*p**2+p**2*g == sp.zeros(4)
    for i in range(4):
        x, y, z = [g[(i+j) % 4, :] for j in (0, 2, 3)]
        m = apply(x.T*x-t*(y.T*z+z.T*y))
        if not i:
            assert apply(m.diagonal()-sp.Matrix([[5/sp.Integer(3), 5*t**2*(v+1),
                                                -5*(v+2)/3, 5*t**2*(v+1)]])) == sp.zeros(1, 4)
        for j in range(4):
            assert not m[j, (j+2) % 4]
            assert not reduce(m[j, (j+1) % 4]+t*m[(j+2) % 4, (j+2) % 4])
    print('s=-16/9 additional generator, four quadrics and anticommutation')


def web():
    s = sp.Symbol('s')
    edge = relations(s)
    # Any symmetrizer is scalar. Use only the first four rows independent of s.
    matrices = [edge[i, :].reshape(4, 4) for i in range(4)]
    a = sp.Matrix(4, 4, sp.symbols('a:16'))
    system = sp.Matrix([(a*m)[i, j]-(a*m)[j, i] for m in matrices for i, j in combinations(range(4), 2)])
    assert system.jacobian(list(a)).nullspace() == [sp.eye(4).reshape(16, 1)]
    identity = sp.eye(4)
    weights = [1, 2, 4, 3]
    exponents = sp.Matrix.vstack(*(identity[(i+2) % 4, :]+identity[(i+3) % 4, :]-2*identity[i, :]
                                  for i in range(4)))
    assert exponents[:3, :3].det() == -5 and exponents*sp.ones(4, 1) == sp.zeros(4, 1)
    assert all(x % 5 == 0 for x in exponents*sp.Matrix(weights))
    # For s=16 the second Fourier modes of the five squares give the four quadrics.
    for i, u in enumerate(weights):
        pairs = Counter(tuple(sorted((j, k))) for j in range(4) for k in range(4)
                        if (weights[j]+weights[k]-2*u) % 5 == 0)
        assert pairs == Counter({(i, i): 1, tuple(sorted(((i+2) % 4, (i+3) % 4))): 2})
    g = identity[:, [2, 0, 3, 1]]*sp.diag(-1, 1, 1, -1)
    assert single_site().col_join(relations(0)*sp.kronecker_product(g, g).T).rank() == 6
    print('Symmetrizers, diagonal index, Fourier construction at 16 and single site at 0')


def cover():
    z, y = sp.symbols('z y')
    s, beta = z**10, z**(-3)
    w, h = -beta**2, (y+2)/s**2
    u, v = h/w**3, -s*h/w
    assert s*beta**3 == z and 1+s**3*w**5 == 0
    eq = y**2-s-4
    assert sp.expand(s*(s**3*h**2-4*s*h-1)-eq) == 0

    def factor(e):
        point = sp.Matrix([((y+2)*z**2+e*z**7)/2, 1, e*z**3, (e*(y+2)*z+z**6)/2])
        coeff = sp.Matrix([-(s*w+e*beta*v/w)/2, e*beta, 1, -(u+e*beta/w)/2])
        assert (e*beta*point-coeff).applyfunc(sp.cancel) == sp.zeros(4, 1)
        assert point.subs(z, 0) == sp.eye(4)[:, 1]
        return point

    checks = relations(s)*sp.kronecker_product(factor(1), factor(-1))
    assert all(sp.rem(value, eq, y) == 0 for value in checks)
    print('Ordered factors on y^2=z^10+4, including z=0')


def recognition():
    from cyclic_five import Outside, recognize
    from verify_edge_etale import changed, examples, twist
    for s in (0, -4, 2, -sp.Rational(1, 3), 16, -sp.Rational(16, 9)):
        r = recognize(relations(s))
        order = 5 if not s else 120 if s in (16, -sp.Rational(16, 9)) else 20
        assert r['parameter'] == str(s) and r['indexed_projective_order'] == order
        assert r['order_five_elements'] == (24 if order == 120 else 4)
        assert r['linear_lift'] == (s != -sp.Rational(16, 9))
        print('Recovered', s, order, r['order_five_elements'], flush=True)
    assert recognize(changed()[1]) == recognize(single_site()) == recognize(relations(0))
    print('Single site, independent bases')
    for r in (relations(1), twist(1, 1), next(examples())[1]):
        try:
            recognize(r)
        except Outside as exc:
            print('Outside', exc)
        else:
            raise AssertionError('Unexpected cyclic-five edge')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--recognize', action='store_true', help='include Singular comparisons')
    args = parser.parse_args()
    assert __debug__
    web()
    cover()
    extra()
    five_points()
    if args.recognize:
        recognition()
