"""The unmarked category of a septic edge over C, from rational input.

Quadrics are symmetric 5 by 5 matrices. Points are nonzero 5 by 1 columns.
No smoothness test on the curve or prescribed normalization is required.
"""
from itertools import product
import sympy as sp

from septic_inverse import Outside, orbit_key, recover


def _rational_matrix(x, shape):
    m = sp.Matrix(x)
    if m.shape != shape or any(a.is_Rational is not True for a in m):
        raise ValueError(f'Expected a rational {shape[0]} by {shape[1]} matrix')
    return m


def kernel(quadrics, points):
    """Kernel of products of the two spaces of hyperplanes, modulo the net."""
    net = [_rational_matrix(a, (5, 5)) for a in quadrics]
    pts = [_rational_matrix(v, (5, 1)) for v in points]
    if len(net) != 3 or any(a != a.T for a in net):
        raise ValueError('Expected three symmetric quadrics')
    if len(pts) != 2 or sp.Matrix.hstack(*pts).rank() != 2:
        raise ValueError('Expected two distinct projective points')
    p, q = pts
    if any((v.T*a*v)[0] != 0 for a, v in product(net, pts)):
        raise Outside('Both points must lie on the curve')
    if not any((p.T*a*q)[0] for a in net):
        raise Outside('The secant line lies on the curve')
    first, second = q.T.nullspace(), p.T.nullspace()
    products = [(a*b.T+b*a.T)/2 for a, b in product(first, second)]
    expanded = sp.Matrix.hstack(*(a.reshape(25, 1) for a in products+net))
    if expanded[:, 16:].rank() != 3:
        raise Outside('Dependent quadrics')
    relations = sp.Matrix.hstack(*expanded.nullspace())[:16, :]
    if relations.shape != (16, 6) or relations.rank() != 6:
        raise ArithmeticError('Expected exactly six relations')
    return relations


def project(values):
    """Canonical net with its two axes, in coordinates r,s,h,x,y."""
    f, p, g, q, d, e, t, lam = map(sp.sympify, values)
    variables = sp.symbols('r s h x y')
    r, s, h, x, y = variables
    H = h**2+lam*r*s
    eqs = [x*y-d*r**2-e*s**2-t*H, r*(x-y)-f*s**2-p*H, s*(x+y)-g*r**2-q*H]
    return [sp.hessian(a, variables)/2 for a in eqs], [sp.eye(5)[:, i] for i in (3, 4)]


def key(edge):
    """Unordered pair of indexed classes. Equality is over C."""
    z = recover(_rational_matrix(edge, (16, 6))).values
    return frozenset((orbit_key(z), orbit_key(z[:-1]+(-z[-1],))))


def category(quadrics, points):
    """Recognize a marked net and compute the geometric category invariant."""
    return key(kernel(quadrics, points))
