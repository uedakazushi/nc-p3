"""Exact inverse for the seven-point, line and conic strata of P_7 = S(2,3).

Rational data, geometric isomorphisms over C. Points have coordinates x,y,z.
In the dual plane the point (a:b:c) represents the line ax+by+cz=0.
"""
from itertools import combinations, combinations_with_replacement

import sympy as sp

x, y, z = coords = sp.symbols('x y z')
a, b, c = dual = sp.symbols('a b c')
u = sp.Symbol('u')
X = sp.Matrix(coords)
L = sp.Matrix(dual)


def _form(poly, degree, variables=coords):
    poly = sp.sympify(poly)
    try:
        f = sp.Poly(poly, *variables, domain=sp.QQ)
    except (sp.CoercionFailed, sp.PolynomialError) as exc:
        raise ValueError('Use rational polynomials') from exc
    if poly.has(sp.Float) or (poly and (not f.is_homogeneous or f.total_degree() != degree)):
        raise ValueError('Expected an exact homogeneous form')
    return f.as_expr()


def _point(point):
    p = sp.Matrix(point)
    if p.shape != (3, 1) or any(not a.is_Rational for a in p) or p == sp.zeros(3, 1):
        raise ValueError('Use three rational coordinates, not all zero')
    return p/next(a for a in p if a)


def _field(f):
    if len(f) != 3:
        raise ValueError('Use three quadrics')
    return sp.Matrix([_form(p, 2) for p in f])


def _mons(n):
    return [sp.prod(t) for t in combinations_with_replacement(coords, n)]


def _coefficients(f, n):
    p = sp.Poly(f, *coords)
    return [p.coeff_monomial(m) for m in _mons(n)]


def divergence_free(field):
    f = _field(field)
    return (f-X*f.jacobian(coords).trace()/4).applyfunc(sp.expand)


def from_net(cubics):
    """Invert a net of cubics including the nonreduced finite base case."""
    if len(cubics) != 3:
        raise ValueError('Use three cubics')
    g = sp.Matrix([_form(p, 3) for p in cubics])
    if sp.Matrix([_coefficients(p, 3) for p in g]).rank() != 3:
        raise ValueError('Expected a basis of a net')
    if sp.gcd_list(list(g)).free_symbols:
        raise ValueError('The base scheme must be finite')
    syz = sp.Matrix([_coefficients(p*v, 4) for p in g for v in coords]).T.nullspace()
    if len(syz) != 1 or not (m := syz[0].reshape(3, 3)).det():
        raise ValueError('The linear syzygy must be unique with three independent entries')
    h = m.T*g
    curl = sp.Matrix([h[(i+2) % 3].diff(coords[(i+1) % 3])
                      -h[(i+1) % 3].diff(coords[(i+2) % 3]) for i in range(3)])
    f = (-curl/4).applyfunc(sp.expand)
    if any(sp.expand(p) for p in X.cross(f)-h):
        raise ArithmeticError('Failed to reconstruct the net by exterior differentiation')
    return f


def from_seven(points):
    """Reconstruct the divergence-free Ore field from seven distinct points."""
    pts = [tuple(_point(p)) for p in points]
    if len(pts) != 7 or len(set(pts)) != 7:
        raise ValueError('Expected seven distinct points')
    def evaluation(n):
        return sp.Matrix([[q.subs(dict(zip(coords, p))) for q in _mons(n)] for p in pts])
    m = evaluation(2)
    if any(m.extract(rows, range(6)).det() == 0 for rows in combinations(range(7), 6)):
        raise ValueError('A conic contains six points')
    basis = evaluation(3).nullspace()
    return from_net(sp.Matrix.hstack(*basis).T*sp.Matrix(_mons(3)))


def from_line(e, e0):
    """Fixed line from monic equations of an affine cubic divisor and subdivisor."""
    def monic(poly):
        if sp.sympify(poly).has(sp.Float):
            raise ValueError('Use exact divisors')
        try:
            g = sp.Poly(poly, u, domain=sp.QQ)
            if g.is_zero:
                raise ValueError('A divisor needs a nonzero equation')
            return g.monic()
        except (sp.CoercionFailed, sp.PolynomialError) as exc:
            raise ValueError('Use rational polynomials in u') from exc
    g, m = monic(e), monic(e0)
    if g.degree() != 3 or not 0 <= m.degree() < 3 or not g.rem(m).is_zero:
        raise ValueError('Expected a degree-three divisor and a proper subdivisor')
    h = sp.Matrix([[0, 1, 0], [0, 0, 1], [-g.nth(i) for i in range(3)]])
    line = sum(m.nth(i)*coords[i] for i in range(3))
    return divergence_free(line*h*X)


def from_conic(q, point):
    q = _form(q, 2)
    if not q:
        raise ValueError('Use a nonzero conic equation')
    return divergence_free(q*_point(point))


def central(field):
    f = divergence_free(field)
    return sp.Matrix([_coefficients(p, 2) for p in f]).rank() < 3


def fixed_divisor(field):
    n = X.cross(_field(field))
    if n.applyfunc(sp.expand) == sp.zeros(3, 1):
        raise ValueError('Zero section')
    return sp.Poly(sp.gcd_list(list(n)), *coords).monic().as_expr()


def branch(field):
    """Discriminant in the dual plane. Only for a finite base scheme."""
    f = _field(field)
    if fixed_divisor(f) != 1:
        raise ValueError('Use a field with finite zero scheme')
    m = sp.hessian(L.dot(f), coords)/2
    return sp.Poly(L.dot(m.adjugate()*L), *dual).monic().as_expr()


def smooth_branch(quartic):
    b4 = _form(quartic, 4, dual)
    for h in dual:
        others = [i for i in dual if i != h]
        gb = sp.groebner([b4.diff(i).subs(h, 1) for i in dual], *others, domain=sp.QQ)
        if not gb.contains(sp.S.One):
            return False
    return True


def geiser(field):
    """Cubics of the plane net determine the degree-eight Geiser map by incidence."""
    f = _field(field)
    if fixed_divisor(f) != 1:
        raise ValueError('Use a field with finite zero scheme')
    ell = X.cross(f)
    bilinear = f.jacobian(coords)*f
    return (ell.dot(bilinear)*f-ell.dot(f.subs(dict(zip(coords, f)), simultaneous=True))*X
            ).applyfunc(sp.expand)
