"""All projective edge maps when a contraction of the linear kernel is injective.

Work over QQ after descent of the two inner intertwiner spaces. A separable
polynomial indexes the geometric solutions. None means that neither contraction
works. An empty scheme is represented by the constant polynomial 1.
"""
from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations, permutations
from math import comb

from flint import fmpq, fmpq_poly
from sympy import Matrix, Poly, Rational, Symbol, eye, symbols, zeros

from edge_corner import constraints, equations
from edge_field import I, ZERO

Z = Symbol('z')


def _c(x):
    if x.degree() > 0:
        raise ValueError('The two inner frames must have descended to QQ')
    a = x[0]
    return Rational(int(a.numerator), int(a.denominator))


def _kernel(source, target, left, right, field):
    forms = constraints(source, target, field)
    images = [equations(g, forms, field) for g in left]
    system = Matrix([[_c(sum((x*y for x, y in zip(block[k], h)), ZERO))
                      for block in images for h in right] for k in range(len(forms))])
    return [v.reshape(len(left), len(right)) for v in system.nullspace()]


def _inverse(a):
    """A left inverse or None."""
    pivots = a.T.rref()[1]
    if len(pivots) < a.cols:
        return None
    proj = eye(a.rows).extract(pivots, range(a.rows))
    return (proj*a).inv()*proj


def _evaluation(cols, v):
    return sum((x*a for x, a in zip(v, cols)), zeros(*cols[0].shape))


def _generic(cols):
    """Certify nonexistence or specialize one nonzero maximal minor."""
    d = cols[0].cols
    x = symbols('t0:'+str(len(cols)))
    e = _evaluation(cols, x)
    pivots = e.T.to_DM().rref_den(method='FF')[2]
    if len(pivots) < d:
        return None
    minor = e.extract(pivots, range(d)).det(method='domain-ge')
    p = Poly(minor, *x, domain='QQ')
    values = []
    for var in x:
        for c in range(d+1):
            q = p.eval(var, c)
            if q:
                values.append(c)
                p = q
                break
        else:
            raise ArithmeticError('Nonzero minor lost in specialization')
    return values


def _choose(kernels, *, quick=False):
    m, n = kernels[0].shape
    d = len(kernels)
    if d > m:
        return None
    cols = [Matrix.hstack(*[p[:, j] for p in kernels]) for j in range(n)]
    for t in (0, 1, 2):
        e = _evaluation(cols, [t**j for j in range(n)])
        inv = _inverse(e)
        if inv is not None:
            return cols, e, inv
    if quick:
        # A separate necessary conjugation test. Failure here is inconclusive.
        for i in range(1, 4):
            e = _evaluation(cols, [(j**3+7*i*j+3*i*i+4) % 17-8 for j in range(n)])
            inv = _inverse(e)
            if inv is not None:
                return cols, e, inv
        return None
    values = _generic(cols)
    if values is None:
        return None
    e = _evaluation(cols, values)
    return cols, e, _inverse(e)


def _space(rows, d):
    if not rows:
        return eye(d)
    basis = Matrix.vstack(*rows).nullspace()
    return Matrix.hstack(*basis) if basis else zeros(d, 0)


def _commuting(cols, e, inv):
    """Maximal simultaneous invariant subspace satisfying the linear constraints."""
    y = [inv*a for a in cols]
    d = e.cols
    relations = [a-e*b for a, b in zip(cols, y)]
    relations.extend(a*b-b*a for a, b in combinations(y, 2))
    u = _space(relations, d)
    while u.cols:
        back = _inverse(u)
        z = [back*a*u for a in y]
        keep = _space([a*u-u*b for a, b in zip(y, z)], u.cols)
        if keep.cols == u.cols:
            return u, z
        u = u*keep
    return zeros(d, 0), []


def _good(u, z, right):
    """Remove generalized eigenblocks on which the right map is singular."""
    if not u.cols:
        return u, []
    n = u.cols
    h = [[sum((g[i, j]*y for g, y in zip(right, z)), zeros(n)) for j in I] for i in I]
    det = zeros(n)
    for p in permutations(I):
        term = eye(n)*(-1)**sum(p[i] > p[j] for i, j in combinations(I, 2))
        for i in I:
            term = term*h[i][p[i]]
        det += term
    basis = (det**n).columnspace()
    if not basis:
        return zeros(u.rows, 0), []
    p = Matrix.hstack(*basis)
    inv = _inverse(p)
    return u*p, [inv*a*p for a in z]


def _univariate(y):
    """Simultaneous eigenlines of the retained simple blocks, over one etale algebra."""
    d = y[0].rows
    for t in range((len(y)-1)*comb(d, 2)+1):
        a = _evaluation(y, [t**j for j in range(len(y))])
        p = Poly(a.charpoly(Z).as_expr(), Z, domain='QQ')
        if p.gcd(p.diff()).degree() == 0:
            break
    else:
        raise ArithmeticError('Expected distinct joint characters on the isomorphism locus')

    powers = [a**j for j in range(d)]
    for t in range(d*(d-1)+1):
        b = Matrix([t**j for j in range(d)])
        m = Matrix.hstack(*(v*b for v in powers))
        if m.det():
            break
    else:
        raise ArithmeticError('Missing cyclic vector')
    coeff = Matrix([[Z**j for j in range(d)]])*m.inv()
    h = Matrix([(coeff*v*b)[0] for v in y])
    # adj(Z I - a) b, nonzero on every geometric factor.
    v = b
    g = b*Z**(d-1)
    for j, c in enumerate(p.all_coeffs()[1:-1], 1):
        v = a*v+c*b
        g += Z**(d-1-j)*v
    return p, g, h


def _poly(x):
    return Poly(x, Z, domain='QQ')


def _flint(expr):
    """Rational univariate expression to FLINT, independent of decimal digit limits."""
    return fmpq_poly([fmpq(int(x.p), int(x.q)) for x in reversed(_poly(expr).all_coeffs())])


@dataclass
class Maps:
    polynomial: Poly
    left: Matrix
    right: Matrix

    @property
    def count(self):
        return int(self.polynomial.degree())

    def record(self):
        def rational(x):
            # Avoid Python's decimal digit limit on coefficients from elimination.
            return str(fmpq(int(x.p), int(x.q)))

        def entries(x):
            f = _poly(x)
            return [rational(f.nth(i)) for i in range(self.count)]

        rec = dict(count=self.count, polynomial=list(map(rational, reversed(self.polynomial.all_coeffs()))))
        if self.count:
            rec.update(left=[entries(x) for x in self.left], right=[entries(x) for x in self.right])
        return rec

    @staticmethod
    def empty():
        return Maps(_poly(1), zeros(4), zeros(4))


def _combine(x, basis, p):
    values = sum((t*s for t, s in zip(x, basis)), zeros(4))
    # Normalize at the first coordinate nonzero on every factor, when possible.
    # A projective pair is valid even without such a coordinate.
    scale = _poly(1)
    for x in values:
        f = _poly(x)
        if f.gcd(p).degree() == 0:
            scale = f.invert(p)
            break
    return values.applyfunc(lambda w: (_poly(w)*scale).rem(p).as_expr())


def _evaluate_maps(kernels, left, right, *, quick=False):
    if not kernels:
        return Maps.empty()
    for swap in (False, True):
        choice = _choose(kernels, quick=quick)
        if choice is not None:
            break
        if len(left) < len(kernels) and len(right) < len(kernels):
            return None
        kernels = [m.T for m in kernels]
        left, right = right, left
    else:
        return None
    cols, e, inv = choice
    u, y = _commuting(cols, e, inv)
    a, b = _good(u, y, right)
    if not a.cols:
        return Maps.empty()
    p, g, h = _univariate(b)
    first = _combine(e*a*g, left, p)
    second = _combine(h, right, p)
    return Maps(p, second, first) if swap else Maps(p, first, second)


def spectrum(source, target, left, right, field):
    """The spaces must contain all first and second maps of geometric isomorphisms."""
    if not left or not right:
        return Maps.empty()
    if len(left)*len(right)-60 > max(len(left), len(right)):
        return None
    kernels = _kernel(source, target, left, right, field)
    bases = [[Matrix(4, 4, list(map(_c, v))) for v in space] for space in (left, right)]
    return _evaluate_maps(kernels, *bases)
