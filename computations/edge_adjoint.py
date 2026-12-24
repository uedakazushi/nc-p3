"""Endomorphisms of a cut, their trace adjoints and necessary projective maps.

All outputs have passed the ordinary 60 by 16 partner test. None means that
a different method is needed, while an empty list or polynomial 1 is decisive.
"""
from __future__ import annotations

from functools import lru_cache

from flint import fmpq, fmpq_mat, fmpq_poly
from sympy import Matrix

from edge_corner import ID, PAIRS, constraints, multiply, nonsingular, partner
from edge_etale import _decode
from edge_field import ONE, ZERO, Linear, transpose
from edge_outer import _nullspace
from edge_spectrum import Maps, _c, _evaluate_maps, _poly


@lru_cache(maxsize=16)
def operator(edge, i, mixed=False):
    """F F* or F F2* on the first matrix algebra, with * for the trace pairing."""
    m = edge.polar_cut(i)
    if not m:
        return ()
    q = edge.field.q

    def reorder(x):
        return [[x[4*a+c][4*b+d] for c, d in PAIRS] for a, b in PAIRS]

    z = reorder(m)
    y = z
    if mixed:
        mt = transpose(m)
        y = reorder([[sum((u*v for u, v in zip(row, col)), ZERO) % q
                      for col in mt] for row in m])
    op = [[sum((z[4*a+b][4*c+d]*y[4*l+k][4*d+c] for c, d in PAIRS), ZERO) % q
           for k, l in PAIRS] for a, b in PAIRS]
    if i in (1, 2) and any(x.degree() > 0 for row in op for x in row):
        raise ArithmeticError('The inner trace operator has not descended')
    return op


def _shuffle(t):
    """The equivariant map X -> sum T(E_ij) X E_ji on matrix operators."""
    return fmpq_mat([[t[4*i+k, 4*j+l] for k, l in PAIRS] for i, j in PAIRS])


def _root(x, field):
    """Either square root in degree at most two. Higher fields use the fallback."""
    def rational(c):
        if c >= 0 and c.numerator.is_square() and c.denominator.is_square():
            return c.sqrt()
        return None

    if field.degree == 1:
        u = rational(x[0])
        return fmpq_poly(u) if u is not None else None
    if field.degree != 2:
        return None
    q = field.q
    a, b = x[0]-q[1]*x[1]/2, x[1]/2
    disc = q[1]**2-4*q[0]
    v = fmpq_poly([q[1], 2])
    if not b:
        u = rational(a)
        if u is not None:
            return fmpq_poly(u)
        t = rational(a/disc)
        return t*v if t is not None else None
    norm = rational(a*a-b*b*disc)
    if norm is None:
        return None
    for e in (norm, -norm):
        u = rational((a+e)/2)
        if u:
            return fmpq_poly(u)+v*(b/(2*u))
    return None


def _line(op, r, field):
    basis = field.kernel([[v-r if i == j else v for j, v in enumerate(row)]
                          for i, row in enumerate(op)], 16)
    return basis[0] if len(basis) == 1 else None


def _form(a, field):
    return sum(multiply(a, a, field)[::5], ZERO)


def _refine(space, e, f, field):
    """Intersect with the two intertwining spaces. Their sum is direct."""
    u = [multiply(x, e, field) for x in space]
    v = [multiply(f, x, field) for x in space]
    for s in (-1, 1):
        rows = transpose([[a+b*s for a, b in zip(y, z)] for y, z in zip(u, v)])
        ker = field.kernel(rows, len(space))
        if ker:
            yield [[sum((a*b for a, b in zip(t, col)), ZERO) % field.q
                    for col in transpose(space)] for t in ker]


def signed_pairs(op, other, source, target, space, field):
    """Complete list of split pairs if enough simple rational eigenlines separate."""
    if not space:
        return []
    if not op or not other or field.degree > 2:
        return None
    if any(x.degree() > 0 for row in op for x in row):
        raise ArithmeticError('The source operator has not descended')
    a = fmpq_mat([[x[0] for x in row] for row in op])
    spaces = [space]
    for r, multiplicity in a.charpoly().roots():
        if multiplicity != 1:
            continue
        e = _line(op, r, field)
        if not nonsingular(e, field):
            continue
        f = _line(other, r, field)
        if f is None or not nonsingular(f, field) or not _form(f, field):
            return []
        c = field.times(_form(e, field), field.inverse(_form(f, field)))
        v = _root(c, field)
        if v is None:
            continue
        if not v or field.times(v, v) != c:
            raise ArithmeticError('Invalid scale of a simple trace eigenline')
        fv = [field.times(v, t) for t in f]
        spaces = [h for g in spaces for h in _refine(g, e, fv, field)]
        if all(len(h) == 1 for h in spaces):
            forms = constraints(source, target, field)
            return [(g, h) for g, in spaces if (h := partner(g, forms, field)) is not None]
    return None


def _join(factors):
    """Chinese remaindering of two matrices on disjoint closed points."""
    if not factors:
        return Maps.empty()
    p = ONE
    for q, _, _ in factors:
        p *= q
    entries = [ZERO]*32
    for q, g, h in factors:
        z = p//q
        s = Linear(q).inverse(z % q)
        entries = [x+z*((s*y) % q) for x, y in zip(entries, g+h, strict=True)]
    a, b = [fmpq_mat([[x[i] for i in range(p.degree())] for x in block])
            for block in (entries[:16], entries[16:])]
    basis = [[ONE if i == j else ZERO for j in range(16)] for i in range(16)]
    return _decode((p, a, b), (basis, basis))


def _column(op, other, g, h):
    """Coefficients of T'(g X h) - g T(X) h and the scalar-product condition."""
    # The input matrices are rational. FLINT handles all the dense products.
    a = fmpq_mat([[g[4*i+k][0]*h[4*l+j][0] for k, l in PAIRS] for i, j in PAIRS])
    m = fmpq_mat(4, 4, [x[0] for x in g])*fmpq_mat(4, 4, [x[0] for x in h])
    return (other*a-a*op).entries()+[x-m[0, 0]*c[0] for x, c in zip(m.entries(), ID)]


def _test(candidates, source, target):
    """Remove extraneous conjugations at each irreducible factor."""
    if candidates is None or not candidates.count:
        return candidates

    def poly(f):
        return fmpq_poly([fmpq(int(x.p), int(x.q)) for x in reversed(_poly(f).all_coeffs())])

    first = list(map(poly, candidates.left))
    factors = []
    for q, e in poly(candidates.polynomial.as_expr()).factor()[1]:
        if e != 1:
            raise ArithmeticError('Repeated adjoint candidate')
        q = q/q.leading_coefficient()
        g = [x % q for x in first]
        field = Linear(q)
        h = partner(g, constraints(source, target, field), field)
        if h is not None:
            factors.append((q, g, h))
    return _join(factors)


def adjoint_maps(op, other, source, target, left, inverse, field, *, mixed=None):
    """Rational edges. The first space intertwines, the second goes backwards."""
    if not left or not inverse:
        return Maps.empty()
    if not op or not other or field.degree != 1:
        return None
    direct = signed_pairs(op, other, source, target, left, field)
    if direct is not None:
        return _join([(fmpq_poly([-i, 1]), g, h) for i, (g, h) in enumerate(direct)])

    def rational(a):
        if any(x.degree() > 0 for row in a for x in row):
            raise ArithmeticError('The conjugation comparison requires rational entries')
        return fmpq_mat([[x[0] for x in row] for row in a])

    m, n = len(left), len(inverse)
    a, b = rational(op), rational(other)
    cols = [_column(a, b, g, h) for g in left for h in inverse]
    kernel = _nullspace(fmpq_mat(cols).transpose())
    if len(kernel) > max(m, n):
        def cuts():
            yield _shuffle(a), _shuffle(b)
            yield _shuffle(a*a), _shuffle(b*b)
            if mixed is not None:
                yield tuple(map(rational, mixed()))

        for t, u in cuts():
            v = fmpq_mat(kernel).transpose()
            eq = fmpq_mat([_column(t, u, g, h) for g in left for h in inverse]).transpose()
            smaller = _nullspace(eq*v)
            if not smaller:
                return Maps.empty()
            kernel = (fmpq_mat(smaller)*v.transpose()).tolist()
        if len(kernel) > max(m, n):
            return None
    basis = [Matrix(m, n, [_c(fmpq_poly(z)) for z in v]) for v in kernel]
    spaces = [[Matrix(4, 4, list(map(_c, v))) for v in space] for space in (left, inverse)]
    candidates = _evaluate_maps(basis, *spaces, quick=True)
    return _test(candidates, source, target)
