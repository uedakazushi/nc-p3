"""Double covers of a Hesse cubic and cubic pencils over the algebraic closure.

All coefficients provided to the inverse are rational. Only the geometric
isomorphism class matters. In particular a scalar in a rank-one matrix is
absorbed in the equation of the double cover, without choosing a square root.
"""
from itertools import combinations
import sympy as sp

from cubic_pencil_category import x, y, z, t, plane, variables, _projective_zero


def hesse(k):
    k = sp.sympify(k)
    if not k.is_Rational or k**3 == 1:
        raise ValueError('Expected a rational Hesse parameter for a smooth cubic')
    return x**3+y**3+z**3-3*k*x*y*z


def _form(g, degree):
    g = sp.sympify(g)
    try:
        p = sp.Poly(g, *plane, domain=sp.QQ)
    except (sp.PolynomialError, sp.CoercionFailed) as exc:
        raise ValueError('Use rational forms in x, y, z') from exc
    if g.has(sp.Float) or not p.is_homogeneous or (g and p.total_degree() != degree):
        raise ValueError('Use exact homogeneous forms of the indicated degree')
    return p.as_expr()


def _mod(g, f):
    return sp.rem(g, f, z).expand()


def contact(k, q, ell):
    """The Hessian quartic on the cubic in the given coordinates."""
    f = hesse(k)
    q, ell = _form(q, 2), _form(ell, 1)
    half = sp.hessian(f+t*q+t**2*ell, variables).subs(t, 0)/2
    return _mod(half.det(), f)


def _gram(d):
    # At (1,-r,0), modulo r^3-1, multiply Delta by 4r^2/9.
    # The result is beta^2-2r*alpha*beta+r^2*alpha^2.
    r = sp.Dummy('r')
    m = sp.zeros(3)
    seen = {}
    for i in range(3):
        j = (i+1) % 3
        p = [0, 0, 0]
        p[i], p[j] = 1, -r
        val = d.subs(dict(zip(plane, p)))
        coeff = sp.Poly(sp.rem(4*r**2*val/9, r**3-1, r), r, domain=sp.QQ)
        for pos, value in ((i, coeff.nth(2)), (j, coeff.nth(0))):
            if value != seen.setdefault(pos, value):
                raise ValueError('Incompatible squares at the flexes')
            m[pos, pos] = value
        m[i, j] = m[j, i] = -coeff.nth(1)/2
    if m.rank() > 1:
        raise ValueError('The symmetric matrix has rank greater than one')
    return m


def reconstruct(k, delta):
    """Return Q, ell, scale with contact(k,Q,ell) = scale*delta modulo f."""
    f = hesse(k)
    d = _mod(_form(delta, 4), f)
    m = _gram(d)
    q, scale = sp.S.Zero, sp.S.One
    if m != sp.zeros(3):
        i = next(j for j in range(3) if m[j, j])
        scale = 1/m[i, i]
        a, b, c = scale*m[:, i]
        q = a*y*z+b*z*x+c*x*y
    residual = _mod(scale*d-contact(k, q, 0), f)
    ell, rest = sp.div(residual, 27*(1-sp.sympify(k)**3)*x*y*z, *plane, domain=sp.QQ)
    if rest or contact(k, q, ell) != (scale*d).expand():
        raise ArithmeticError('Flex interpolation did not recover the quartic')
    return q, ell, scale


def simple_branch(k, delta):
    """True when the branch divisor consists of twelve distinct points."""
    f = hesse(k)
    d = _mod(_form(delta, 4), f)
    minors = [f.diff(a)*d.diff(b)-f.diff(b)*d.diff(a)
              for a, b in combinations(plane, 2)]
    return not _projective_zero([f, d]+minors)
