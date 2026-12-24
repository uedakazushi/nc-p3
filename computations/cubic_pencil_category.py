"""Central R(1,3), a cubic surface pencil and an adjunction form.

Use exact rational coefficients. The chosen hyperplane is t=0 and the
coordinates in both positions are x,y,z,t, with six relations as columns.
No smoothness of the point scheme of the algebra is required.
"""
from functools import lru_cache
from itertools import combinations, combinations_with_replacement

import sympy as sp


x, y, z, t = variables = sp.symbols('x y z t')
plane = variables[:3]
monomials = tuple(sp.prod(c) for c in combinations_with_replacement(variables, 3)
                  if c != (t, t, t))


def _check(g, omega):
    g, omega = map(sp.sympify, (g, omega))
    if g.has(sp.Float) or not omega.is_Rational:
        raise ValueError('Use exact rational coefficients')
    try:
        poly = sp.Poly(g, *variables, domain=sp.QQ)
    except (sp.PolynomialError, sp.CoercionFailed) as exc:
        raise ValueError('Use a rational polynomial in x,y,z,t') from exc
    if not poly.is_homogeneous or poly.total_degree() != 3:
        raise ValueError('Expected a homogeneous cubic')
    g = poly.as_expr()-poly.coeff_monomial(t**3)*t**3
    if not g.subs(t, 0):
        raise ValueError('The plane must not be a component')
    return g, omega


def _projective_zero(polynomials):
    for v in plane:
        others = [u for u in plane if u != v]
        basis = sp.groebner([p.subs(v, 1) for p in polynomials], *others, domain=sp.QQ)
        if not basis.contains(sp.S.One):
            return True
    return False


def smooth(g):
    """Smoothness of the plane cubic, not of the chosen surface."""
    g, _ = _check(g, 0)
    return not _projective_zero([g.subs(t, 0).diff(v) for v in plane])


def _admissible(g, omega):
    h = sp.hessian(g.subs(t, 0), plane)/6
    h += omega*sp.Matrix([[0, z, -y], [-z, 0, x], [y, -x, 0]])
    pairs = list(combinations(range(3), 2))
    return not _projective_zero([h.extract(a, b).det() for a in pairs for b in pairs])


def _derivatives(g, omega):
    def matrix(i):
        r = sp.hessian(g.diff(plane[i]), variables)/6
        a, b = (i+1) % 3, (i+2) % 3
        r[a, b] += omega
        r[b, a] -= omega
        return r.reshape(16, 1)
    return sp.Matrix.hstack(*(matrix(i) for i in range(3)))


def relations(g, omega):
    """Construct a marked edge. The scalar denotes the numerator of the residue."""
    g, omega = _check(g, omega)
    if not _admissible(g, omega):
        raise ValueError('A polar matrix has rank at most one')
    comm = sp.zeros(16, 3)
    for i in range(3):
        comm[12+i, i], comm[4*i+3, i] = 1, -1
    return comm.row_join(_derivatives(g, omega))


@lru_cache(None)
def _basis():
    return tuple(_derivatives(m, 0) for m in monomials)+(_derivatives(sp.S.Zero, 1),)


def pencil(edge):
    """Recover G modulo t^3 and omega, up to common scale, in the marked frame."""
    r = sp.Matrix(edge)
    if r.shape != (16, 6) or any(a.is_Rational is not True for a in r) or r.rank() != 6:
        raise ValueError('Expected a rational 16 by 6 matrix of rank six')
    ann = sp.Matrix.hstack(*r.T.nullspace()).T
    linear = sp.Matrix.hstack(*((ann*b).reshape(30, 1) for b in _basis()))
    kernels = linear.nullspace()
    if len(kernels) != 1:
        raise ValueError('No unique admissible pencil with this central mark')
    v = kernels[0]
    v = v/next(a for a in v if a)
    g = sum(m*a for m, a in zip(monomials, v))
    omega = v[-1]
    if ann*relations(g, omega) != sp.zeros(10, 6):
        raise ValueError('The proposed central commutators are not in the edge')
    return g, omega
